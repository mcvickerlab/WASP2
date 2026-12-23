#![forbid(unsafe_code)]
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use rayon::prelude::*;
use rust_htslib::{bam, bam::ext::BamRecordExtensions, bam::record::Aux, bam::Read as BamRead};
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::HashMap;
use std::fmt::Write as FmtWrite;
use std::path::Path;

use crate::bam_counter::{
    fragment_key_parts, invalid_mate_identity, pack_fragment_key, record_ws_is_zero, snv_eligible,
    Allele, CompactFragmentKey, FragmentVote, FETCH_CLUSTER_GAP,
};
use crate::cigar_utils::find_query_position;

/// Per-cell (single-cell) BAM allele counter using rust-htslib with batched fetching.
///
/// Mirrors the bulk `BamCounter::process_chromosome_reads` structure, but produces
/// per-(SNP, barcode) allele counts instead of aggregate per-SNP counts. The Python
/// reference being mirrored is `count_bc_snp_alleles` in
/// `src/counting/count_alleles_sc.py`.
///
/// Parity invariants (must hold vs. the Python reference):
///   * a query name contributes at most once per cell and chromosome
///   * each read is assigned to the EARLIEST-overlap SNP by encounter index
///   * SNP single-base classification via `record.seq()[qpos]` (A/C/G/T/N)
///   * barcode read from the `CB` aux tag; reads with no CB are skipped
///   * barcodes absent from `bc_dict` are skipped (matches Python)
///   * `min_qual` defaults to 0 (no quality filtering)
///   * counts are u32
#[pyclass]
pub struct BamCounterSC {
    bam_path: String,
}

type ScCoo = Vec<(u32, u32, u32, u32, u32)>;
type ScQc = HashMap<String, HashMap<String, u64>>;
type ScCounts = FxHashMap<(u32, usize), (u32, u32, u32)>;

#[derive(Default)]
struct ScChromStats {
    num_snps: u64,
    num_barcodes: u64,
    reads_counted: u64,
    reads_skipped_no_barcode: u64,
    reads_skipped_barcode_no_index: u64,
    reads_skipped_prev_counted: u64,
    reads_skipped_no_sequence: u64,
    reads_skipped_no_aln_pos: u64,
    reads_skipped_seq_error: u64,
}

impl ScChromStats {
    fn into_map(self) -> HashMap<String, u64> {
        [
            ("num_snps", self.num_snps),
            ("num_barcodes", self.num_barcodes),
            ("reads_counted", self.reads_counted),
            ("reads_skipped_no_barcode", self.reads_skipped_no_barcode),
            (
                "reads_skipped_barcode_no_index",
                self.reads_skipped_barcode_no_index,
            ),
            (
                "reads_skipped_prev_counted",
                self.reads_skipped_prev_counted,
            ),
            ("reads_skipped_no_sequence", self.reads_skipped_no_sequence),
            ("reads_skipped_no_aln_pos", self.reads_skipped_no_aln_pos),
            ("reads_skipped_seq_error", self.reads_skipped_seq_error),
        ]
        .into_iter()
        .filter(|(name, value)| *value > 0 || *name == "num_barcodes")
        .map(|(name, value)| (name.into(), value))
        .collect()
    }
}

#[derive(Debug, Clone)]
struct ScRegion {
    snp_idx: u32, // stable SNP index (the `index` column from the Python snp_df)
    chrom: String,
    pos: u32,           // 1-based position from Python
    ref_allele: String, // Full reference allele
    alt_allele: String, // Full alternate allele
}

impl ScRegion {
    /// Returns true if this variant is a simple SNP (single base change)
    #[cfg(test)]
    fn is_snp(&self) -> bool {
        self.ref_allele.len() == 1 && self.alt_allele.len() == 1
    }
}

// PyO3 expands #[pymethods] into impl blocks that trigger non_local_definitions warnings;
// suppress the noise until we restructure.
#[allow(non_local_definitions)]
#[pymethods]
impl BamCounterSC {
    #[new]
    fn new(bam_path: String) -> PyResult<Self> {
        if !Path::new(&bam_path).exists() {
            return Err(PyErr::new::<pyo3::exceptions::PyFileNotFoundError, _>(
                format!("BAM file not found: {bam_path}"),
            ));
        }

        Ok(BamCounterSC { bam_path })
    }

    /// Count alleles at variant positions per cell barcode using batched fetching.
    ///
    /// Args:
    ///     regions: List of (snp_idx, chrom, pos, ref, alt) tuples
    ///     bc_dict: Dict mapping cell barcode string -> integer index
    ///     min_qual: Minimum base quality (default: 0 for WASP2 compatibility)
    ///     threads: Number of worker threads (default: 1). >1 enables Rayon per-chromosome parallelism.
    ///
    /// Returns:
    ///     List of (snp_idx, bc_idx, ref_count, alt_count, other_count) COO tuples (nonzero only)
    #[pyo3(signature = (regions, bc_dict, min_qual=0, threads=1))]
    fn count_bc_alleles(
        &self,
        py: Python<'_>,
        regions: &Bound<'_, PyList>,
        bc_dict: &Bound<'_, PyDict>,
        min_qual: u8,
        threads: usize,
    ) -> PyResult<ScCoo> {
        self.count_bc_alleles_with_stats(py, regions, bc_dict, min_qual, threads)
            .map(|(counts, _)| counts)
    }

    /// Return the COO counts and native per-chromosome counting diagnostics.
    #[pyo3(signature = (regions, bc_dict, min_qual=0, threads=1))]
    fn count_bc_alleles_with_stats(
        &self,
        py: Python<'_>,
        regions: &Bound<'_, PyList>,
        bc_dict: &Bound<'_, PyDict>,
        min_qual: u8,
        threads: usize,
    ) -> PyResult<(ScCoo, ScQc)> {
        // Parse Python regions
        let mut rust_regions = Vec::with_capacity(regions.len());
        for item in regions.iter() {
            let tuple = item.cast::<PyTuple>()?;
            let snp_idx: u32 = tuple.get_item(0)?.extract()?;
            let chrom: String = tuple.get_item(1)?.extract()?;
            let pos: u32 = tuple.get_item(2)?.extract()?;
            let ref_allele: String = tuple.get_item(3)?.extract()?;
            let alt_allele: String = tuple.get_item(4)?.extract()?;

            if ref_allele.is_empty() {
                return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
                    "Empty ref_allele for variant at {chrom}:{pos}"
                )));
            }
            if alt_allele.is_empty() {
                return Err(PyErr::new::<pyo3::exceptions::PyValueError, _>(format!(
                    "Empty alt_allele for variant at {chrom}:{pos}"
                )));
            }

            rust_regions.push(ScRegion {
                snp_idx,
                chrom,
                pos,
                ref_allele,
                alt_allele,
            });
        }

        // Parse barcode dict into an FxHashMap so it can cross the GIL boundary with fast lookups.
        let mut bc_map: FxHashMap<String, usize> = FxHashMap::default();
        bc_map.reserve(bc_dict.len());
        for (k, v) in bc_dict.iter() {
            let bc: String = k.extract()?;
            let idx: usize = v.extract()?;
            bc_map.insert(bc, idx);
        }

        py.detach(|| self.count_bc_alleles_impl_fx(&rust_regions, &bc_map, min_qual, threads))
    }
}

impl BamCounterSC {
    #[cfg(test)]
    fn count_bc_alleles_impl(
        &self,
        regions: &[ScRegion],
        bc_dict: &HashMap<String, usize>,
        min_qual: u8,
        threads: usize,
    ) -> PyResult<(ScCoo, ScQc)> {
        let mut bc_map: FxHashMap<String, usize> = FxHashMap::default();
        bc_map.reserve(bc_dict.len());
        for (k, &v) in bc_dict {
            bc_map.insert(k.clone(), v);
        }
        self.count_bc_alleles_impl_fx(regions, &bc_map, min_qual, threads)
    }

    fn count_bc_alleles_impl_fx(
        &self,
        regions: &[ScRegion],
        bc_dict: &FxHashMap<String, usize>,
        min_qual: u8,
        threads: usize,
    ) -> PyResult<(ScCoo, ScQc)> {
        // Group regions by chromosome while preserving encounter order
        let grouped = self.group_regions_by_chrom(regions);

        let process = |(chrom, chrom_regions): &(String, Vec<(usize, ScRegion)>)| {
            self.process_chromosome_reads(chrom, chrom_regions, bc_dict, min_qual)
                .map(|(counts, stats)| (chrom.clone(), counts, stats))
        };
        let partials: Vec<_> = if threads > 1 {
            crate::combinatorics_cli::shared_rayon_pool(threads)
                .map_err(PyErr::new::<pyo3::exceptions::PyRuntimeError, _>)?
                .install(|| {
                    grouped
                        .par_iter()
                        .map(process)
                        .collect::<PyResult<Vec<_>>>()
                })?
        } else {
            grouped.iter().map(process).collect::<PyResult<Vec<_>>>()?
        };
        let total_entries: usize = partials.iter().map(|(_, p, _)| p.len()).sum();
        let mut combined: ScCounts = FxHashMap::default();
        combined.reserve(total_entries);
        let mut qc = HashMap::with_capacity(partials.len());
        for (chrom, partial, stats) in partials {
            qc.insert(chrom, stats);
            for (key, (r, a, o)) in partial {
                let entry = combined.entry(key).or_insert((0, 0, 0));
                entry.0 += r;
                entry.1 += a;
                entry.2 += o;
            }
        }

        // Emit COO: only nonzero entries (per-allele counts are always >0 by construction here,
        // since we only insert on an actual classification).
        let mut out: Vec<(u32, u32, u32, u32, u32)> = Vec::with_capacity(combined.len());
        for ((snp_idx, bc_idx), (r, a, o)) in combined {
            out.push((snp_idx, bc_idx as u32, r, a, o));
        }

        Ok((out, qc))
    }

    /// Process a single chromosome SNP-major with clustered fetching + sliding active record window.
    ///
    /// Resolve paired calls within each cell at the first classifiable site.
    /// A REF/ALT conflict consumes the fragment without emitting a count.
    /// A deletion or missing base leaves the fragment available for later sites.
    ///
    /// Coalesces monotonically ordered nearby variants (gap <= 16 KiB) into a single BAM fetch
    /// while preserving exact per-variant BAM record order, `htslib::bam_endpos` overlap semantics,
    /// and QC statistics.
    ///
    /// Returns a map keyed by (snp_idx, bc_idx) -> (ref, alt, other).
    fn process_chromosome_reads(
        &self,
        chrom: &str,
        regions: &[(usize, ScRegion)],
        bc_dict: &FxHashMap<String, usize>,
        min_qual: u8,
    ) -> PyResult<(ScCounts, HashMap<String, u64>)> {
        let mut bam = bam::IndexedReader::from_path(&self.bam_path).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open BAM: {e}"))
        })?;

        // Multithreaded BGZF decode. Defaults to 2 background decode threads, which
        // accelerates the load-imbalance tail (when only the largest chromosomes
        // remain and most Rayon workers are idle): whole-genome 60.4s -> 40.5s in
        // benchmarking, bit-identical. Set WASP2_RUST_BGZF_THREADS=0 to disable.
        // Only changes decode threading, never record order/bytes.
        let bgzf_threads: usize = std::env::var("WASP2_RUST_BGZF_THREADS")
            .ok()
            .and_then(|s| s.parse().ok())
            .unwrap_or(2);
        if bgzf_threads > 0 {
            let _ = bam.set_threads(bgzf_threads);
        }

        let mut counts: ScCounts = FxHashMap::default();
        let mut stats = ScChromStats::default();
        let mut barcodes: FxHashSet<&str> = FxHashSet::default();

        if regions.is_empty() {
            return Ok((counts, stats.into_map()));
        }

        let mut seen_by_cell: FxHashMap<usize, FxHashSet<CompactFragmentKey>> =
            FxHashMap::default();
        let tid = bam.header().tid(chrom.as_bytes());

        let mut skipped_records: u32 = 0;
        const MAX_SKIP_WARNINGS: u32 = 5;

        let region_fetch_bounds = |region: &ScRegion| -> (i64, i64, i64, bool) {
            let start = (region.pos.saturating_sub(1)) as i64;
            let end = (start + (region.ref_allele.len().max(1) as i64)).max(region.pos as i64);
            let region_is_indel = region.ref_allele.len() != 1 || region.alt_allele.len() != 1;
            let (fetch_start, fetch_end) = if region_is_indel {
                (start.saturating_sub(50), end + 50)
            } else {
                (start, end)
            };
            (start, fetch_start, fetch_end, region_is_indel)
        };

        type CellVotes<'a> = FxHashMap<CompactFragmentKey, (FragmentVote, &'a str)>;
        let mut votes: FxHashMap<usize, CellVotes<'_>> = FxHashMap::default();
        let mut free_cell_maps: Vec<CellVotes<'_>> = Vec::new();
        let mut key_buf: Vec<u8> = Vec::with_capacity(96);
        let mut lid_buf: String = String::with_capacity(64);
        let mut active: Vec<(i64, bam::Record)> = Vec::new();
        let mut next_active: Vec<(i64, bam::Record)> = Vec::new();
        let mut free_records: Vec<bam::Record> = Vec::new();

        let mut cursor = 0usize;
        while cursor < regions.len() {
            let (_, first_fetch_start, first_fetch_end, _) =
                region_fetch_bounds(&regions[cursor].1);
            let Some(tid_u32) = tid else {
                eprintln!(
                    "[WARN] Failed to fetch {chrom}:{first_fetch_start}-{first_fetch_end}: unknown reference sequence. Skipping variant."
                );
                cursor += 1;
                continue;
            };

            let mut prev_start = first_fetch_start;
            let mut cluster_end = first_fetch_end;
            let mut cluster_hi = cursor + 1;
            while cluster_hi < regions.len() {
                let (_, next_start, next_end, _) = region_fetch_bounds(&regions[cluster_hi].1);
                if next_start < prev_start || next_start > cluster_end + FETCH_CLUSTER_GAP {
                    break;
                }
                prev_start = next_start;
                cluster_end = cluster_end.max(next_end);
                cluster_hi += 1;
            }

            if let Err(e) = bam.fetch((tid_u32, first_fetch_start, cluster_end)) {
                eprintln!(
                    "[WARN] Failed to fetch {chrom}:{first_fetch_start}-{first_fetch_end}: {e}. Skipping variant."
                );
                cursor += 1;
                continue;
            }

            let mut pending: Option<(i64, bam::Record)> = None;
            let mut eof = false;

            // SNP-major: iterate variants in INPUT ORDER (the encounter index is the
            // stable order from Python's snp_list).
            for (_enc_idx, region) in &regions[cursor..cluster_hi] {
                let (target_ref_pos, fetch_start, fetch_end, region_is_indel) =
                    region_fetch_bounds(region);

                next_active.clear();
                for entry in active.drain(..) {
                    if entry.0 > fetch_start {
                        next_active.push(entry);
                    } else {
                        free_records.push(entry.1);
                    }
                }
                std::mem::swap(&mut active, &mut next_active);

                if let Some((p_end, p_rec)) = pending.take() {
                    if p_rec.pos() < fetch_end {
                        if p_end > fetch_start {
                            active.push((p_end, p_rec));
                        } else {
                            free_records.push(p_rec);
                        }
                    } else {
                        pending = Some((p_end, p_rec));
                    }
                }

                if pending.is_none() && !eof {
                    let mut rec = free_records.pop().unwrap_or_default();
                    loop {
                        match bam.read(&mut rec) {
                            Some(Ok(())) => {
                                if !snv_eligible(&rec, true) {
                                    continue;
                                }
                                let ref_end = rec.reference_end();
                                if rec.pos() >= fetch_end {
                                    pending = Some((ref_end, rec));
                                    break;
                                }
                                if ref_end > fetch_start {
                                    active.push((ref_end, rec));
                                    rec = free_records.pop().unwrap_or_default();
                                }
                            }
                            Some(Err(e)) => {
                                skipped_records += 1;
                                if skipped_records <= MAX_SKIP_WARNINGS {
                                    eprintln!(
                                        "[WARN] Skipped corrupted BAM record on {chrom}: {e}"
                                    );
                                }
                                continue;
                            }
                            None => {
                                eof = true;
                                free_records.push(rec);
                                break;
                            }
                        }
                    }
                }

                let mut lid_ready = false;

                for (_, record) in &active {
                    if record.pos() >= fetch_end {
                        break;
                    }

                    // Read the CB (cell barcode) aux tag; skip reads without one.
                    // Borrowed &str (no allocation); map to index then drop the borrow.
                    let cb = match record.aux(b"CB") {
                        Ok(Aux::String(s)) => s,
                        _ => {
                            stats.reads_skipped_no_barcode += 1;
                            continue;
                        }
                    };
                    // Map barcode -> index via bc_dict; skip barcodes not present (matches Python).
                    let (barcode, &bc_idx) = match bc_dict.get_key_value(cb) {
                        Some(entry) => entry,
                        None => {
                            stats.reads_skipped_barcode_no_index += 1;
                            continue;
                        }
                    };
                    let (rg, name) = fragment_key_parts(record)?;
                    let key_slice = pack_fragment_key(&mut key_buf, rg, name);
                    if seen_by_cell
                        .get(&bc_idx)
                        .is_some_and(|seen| seen.contains(key_slice))
                    {
                        stats.reads_skipped_prev_counted += 1;
                        continue;
                    }
                    let cell = votes
                        .entry(bc_idx)
                        .or_insert_with(|| free_cell_maps.pop().unwrap_or_default());
                    if !region_is_indel && invalid_mate_identity(record) {
                        if let Some(slot) = cell.get_mut(key_slice) {
                            *slot = (FragmentVote::invalid_mate(), barcode.as_str());
                        } else {
                            cell.insert(
                                Box::from(key_slice),
                                (FragmentVote::invalid_mate(), barcode.as_str()),
                            );
                        }
                        continue;
                    }
                    let previous = cell.get_mut(key_slice);
                    if previous.is_some() {
                        stats.reads_skipped_prev_counted += 1;
                        if region_is_indel {
                            continue;
                        }
                    }
                    if record.seq_len() == 0 {
                        if previous.is_none() {
                            stats.reads_skipped_no_sequence += 1;
                        }
                        continue;
                    }

                    let wi_call = if let Ok(Aux::String(wi_s)) = record.aux(b"WI") {
                        if let Ok(Aux::String(wa_s)) = record.aux(b"WA") {
                            if !lid_ready {
                                lid_buf.clear();
                                let _ = write!(
                                    &mut lid_buf,
                                    "{chrom}:{}:{}:{}",
                                    region.pos, region.ref_allele, region.alt_allele
                                );
                                lid_ready = true;
                            }
                            wi_s.split(',')
                                .zip(wa_s.split(','))
                                .find(|&(lid, call_s)| {
                                    lid == lid_buf && (call_s == "REF" || call_s == "ALT")
                                })
                                .map(|(_, call_s)| call_s)
                        } else {
                            None
                        }
                    } else {
                        None
                    };

                    let allele = if let Some(call) = wi_call {
                        Allele::certified(call)
                    } else {
                        if record_ws_is_zero(record) || region_is_indel {
                            continue;
                        }
                        let Some(qpos) = find_query_position(record, target_ref_pos) else {
                            if previous.is_none() {
                                stats.reads_skipped_no_aln_pos += 1;
                            }
                            continue;
                        };
                        let quals = record.qual();
                        if min_qual > 0
                            && (qpos >= quals.len() || quals[qpos] == 255 || quals[qpos] < min_qual)
                        {
                            continue;
                        }
                        let seq = record.seq();
                        if qpos >= seq.len() {
                            if previous.is_none() {
                                stats.reads_skipped_seq_error += 1;
                            }
                            continue;
                        }
                        let base: &[u8] = match seq[qpos] {
                            b'A' => b"A",
                            b'C' => b"C",
                            b'G' => b"G",
                            b'T' => b"T",
                            b'N' => b"N",
                            _ => b"",
                        };
                        Allele::classify(base, &region.ref_allele, &region.alt_allele)
                    };

                    if let Some((vote, _)) = previous {
                        vote.observe(allele);
                    } else {
                        cell.insert(
                            Box::from(key_slice),
                            (FragmentVote::new(allele), barcode.as_str()),
                        );
                    }
                }
                for (bc_idx, mut cell) in votes.drain() {
                    if !cell.is_empty() {
                        let seen = seen_by_cell.entry(bc_idx).or_default();
                        for (name, (vote, barcode)) in cell.drain() {
                            if vote.has_invalid_mate() {
                                continue;
                            }
                            seen.insert(name);
                            if let Some(allele) = vote.resolve() {
                                allele.count(counts.entry((region.snp_idx, bc_idx)).or_default());
                                barcodes.insert(barcode);
                                stats.reads_counted += 1;
                            }
                        }
                    }
                    if free_cell_maps.len() < 1024 {
                        free_cell_maps.push(cell);
                    }
                }
                stats.num_snps += 1;
            }

            for (_, rec) in active.drain(..) {
                free_records.push(rec);
            }
            if let Some((_, rec)) = pending.take() {
                free_records.push(rec);
            }
            cursor = cluster_hi;
        }
        stats.num_barcodes = barcodes.len() as u64;

        if skipped_records > 0 {
            eprintln!(
                "[WARN] Skipped {} corrupted BAM record(s) on {} (shown first {})",
                skipped_records,
                chrom,
                MAX_SKIP_WARNINGS.min(skipped_records)
            );
        }

        Ok((counts, stats.into_map()))
    }

    /// Group regions by chromosome while preserving encounter order.
    fn group_regions_by_chrom(
        &self,
        regions: &[ScRegion],
    ) -> Vec<(String, Vec<(usize, ScRegion)>)> {
        let mut grouped: Vec<Vec<(usize, ScRegion)>> = Vec::new();
        let mut chrom_order: Vec<String> = Vec::new();
        let mut chrom_index: FxHashMap<String, usize> = FxHashMap::default();

        for (idx, region) in regions.iter().enumerate() {
            if let Some(&i) = chrom_index.get(&region.chrom) {
                grouped[i].push((idx, region.clone()));
            } else {
                let i = grouped.len();
                chrom_index.insert(region.chrom.clone(), i);
                chrom_order.push(region.chrom.clone());
                grouped.push(vec![(idx, region.clone())]);
            }
        }

        chrom_order.into_iter().zip(grouped).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::{BamCounterSC, ScRegion};

    #[test]
    fn native_qc_tracks_snp_fetch_events_without_recounting() {
        use rust_htslib::bam::{
            self,
            record::{Aux, Cigar, CigarString},
        };
        use std::collections::HashMap;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("qc.bam");
        let mut header = bam::Header::new();
        header.push_record(
            bam::header::HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        {
            let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
            for (name, barcode, gap) in [
                ("known", Some("cell"), false),
                ("unknown", Some("other"), false),
                ("no_cb", None, false),
                ("gap", Some("cell"), true),
            ] {
                let mut read = bam::Record::new();
                let cigar = if gap {
                    vec![Cigar::Match(10), Cigar::Del(1), Cigar::Match(20)]
                } else {
                    vec![Cigar::Match(30)]
                };
                read.set(
                    name.as_bytes(),
                    Some(&CigarString(cigar)),
                    &[b'A'; 30],
                    &[30; 30],
                );
                read.set_tid(0);
                read.set_pos(90);
                read.set_flags(0);
                if let Some(cb) = barcode {
                    read.push_aux(b"CB", Aux::String(cb)).unwrap();
                }
                writer.write(&read).unwrap();
            }
        }
        bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
        let regions: Vec<_> = [101, 111]
            .into_iter()
            .enumerate()
            .map(|(i, pos)| ScRegion {
                snp_idx: i as u32,
                chrom: "chr1".into(),
                pos,
                ref_allele: "A".into(),
                alt_allele: "G".into(),
            })
            .collect();
        let counter = BamCounterSC {
            bam_path: path.to_str().unwrap().into(),
        };
        for threads in [1, 4] {
            let (counts, qc) = counter
                .count_bc_alleles_impl(&regions, &HashMap::from([("cell".into(), 0)]), 0, threads)
                .unwrap();
            assert_eq!(counts.len(), 2);
            assert_eq!(
                qc["chr1"],
                HashMap::from([
                    ("num_snps".into(), 2),
                    ("num_barcodes".into(), 1),
                    ("reads_counted".into(), 2),
                    ("reads_skipped_prev_counted".into(), 1),
                    ("reads_skipped_no_barcode".into(), 2),
                    ("reads_skipped_barcode_no_index".into(), 2),
                    ("reads_skipped_no_aln_pos".into(), 1),
                ])
            );
        }
    }

    #[test]
    fn groups_sc_regions_by_chrom_preserving_order() {
        let counter = BamCounterSC {
            bam_path: "dummy.bam".to_string(),
        };
        let regions = vec![
            ScRegion {
                snp_idx: 0,
                chrom: "chr1".into(),
                pos: 10,
                ref_allele: "A".into(),
                alt_allele: "G".into(),
            },
            ScRegion {
                snp_idx: 1,
                chrom: "chr1".into(),
                pos: 20,
                ref_allele: "C".into(),
                alt_allele: "T".into(),
            },
            ScRegion {
                snp_idx: 2,
                chrom: "chr2".into(),
                pos: 5,
                ref_allele: "T".into(),
                alt_allele: "C".into(),
            },
        ];

        let grouped = counter.group_regions_by_chrom(&regions);
        assert_eq!(grouped.len(), 2, "expected two chromosome groups");
        assert_eq!(grouped[0].0, "chr1");
        assert_eq!(grouped[1].0, "chr2");
        assert_eq!(grouped[0].1.len(), 2);
        assert_eq!(grouped[1].1.len(), 1);
        // Encounter order preserved; snp_idx travels with the region.
        assert_eq!(grouped[0].1[0].1.pos, 10);
        assert_eq!(grouped[0].1[0].1.snp_idx, 0);
        assert_eq!(grouped[0].1[1].1.pos, 20);
        assert_eq!(grouped[0].1[1].1.snp_idx, 1);
        assert_eq!(grouped[1].1[0].1.snp_idx, 2);
    }

    #[test]
    fn sc_region_is_snp_classification() {
        let snp = ScRegion {
            snp_idx: 0,
            chrom: "chr1".into(),
            pos: 1,
            ref_allele: "A".into(),
            alt_allele: "G".into(),
        };
        assert!(snp.is_snp());

        let indel = ScRegion {
            snp_idx: 1,
            chrom: "chr1".into(),
            pos: 1,
            ref_allele: "A".into(),
            alt_allele: "AG".into(),
        };
        assert!(!indel.is_snp());
    }

    #[test]
    fn sc_counter_counts_wi_wa_indels_and_respects_ws0_guard() {
        use rust_htslib::bam::{
            self,
            record::{Aux, Cigar, CigarString},
        };
        use std::collections::HashMap;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sc_indel.bam");
        let mut header = bam::Header::new();
        header.push_record(
            bam::header::HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        {
            let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
            let mut read = bam::Record::new();
            read.set(
                b"sc_frag_1",
                Some(&CigarString(vec![Cigar::Match(30)])),
                &[b'A'; 30],
                &[35; 30],
            );
            read.set_tid(0);
            read.set_pos(95);
            read.set_flags(0);
            read.push_aux(b"CB", Aux::String("AAACGAAC-1")).unwrap();
            read.push_aux(b"WI", Aux::String("chr1:101:A:ATGCTAG"))
                .unwrap();
            read.push_aux(b"WA", Aux::String("ALT")).unwrap();
            read.push_aux(b"WS", Aux::I32(0)).unwrap();
            writer.write(&read).unwrap();
        }
        bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
        let counter = BamCounterSC {
            bam_path: path.to_str().unwrap().into(),
        };
        let regions = vec![
            ScRegion {
                snp_idx: 0,
                chrom: "chr1".into(),
                pos: 105,
                ref_allele: "A".into(),
                alt_allele: "G".into(),
            },
            ScRegion {
                snp_idx: 1,
                chrom: "chr1".into(),
                pos: 101,
                ref_allele: "A".into(),
                alt_allele: "ATGCTAG".into(),
            },
        ];
        let (coo, _qc) = counter
            .count_bc_alleles_impl(&regions, &HashMap::from([("AAACGAAC-1".into(), 7)]), 0, 1)
            .unwrap();
        // Uncertified SNP at 105 is guarded by WS:i:0; indel at 101 is counted as ALT on bc_idx=7:
        assert_eq!(coo, vec![(1, 7, 0, 1, 0)]);
    }

    #[test]
    fn sc_counter_is_thread_invariant_across_clusters_indels_and_out_of_order_sites() {
        use rust_htslib::bam::{
            self,
            record::{Aux, Cigar, CigarString},
        };
        use std::collections::HashMap;

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sc_cluster_inv.bam");
        let mut header = bam::Header::new();
        for sn in ["chr1", "chr2", "chr3", "chr4"] {
            header.push_record(
                bam::header::HeaderRecord::new(b"SQ")
                    .push_tag(b"SN", sn)
                    .push_tag(b"LN", 100_000),
            );
        }
        {
            let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
            for tid in 0..4i32 {
                // Dense cluster + nearby indel (triggers fetch_start shrink from 99 -> 64) + far cluster (>16 KiB)
                // Records must be written in coordinate order for BAI indexing.
                for (pos, qname, cb, seq_base, wi) in [
                    (
                        70i64,
                        "r_indel",
                        Some("BC1"),
                        b'A',
                        Some(format!("chr{}:115:A:ACG", tid + 1)),
                    ),
                    (90i64, "r1", Some("BC1"), b'A', None),
                    (90i64, "r2", Some("BC2"), b'G', None),
                    (90i64, "r3", None, b'A', None),
                    (90i64, "r4", Some("UNKNOWN"), b'A', None),
                    (50_000i64, "r_far", Some("BC2"), b'G', None),
                ] {
                    let mut read = bam::Record::new();
                    read.set(
                        qname.as_bytes(),
                        Some(&CigarString(vec![Cigar::Match(30)])),
                        &[seq_base; 30],
                        &[35; 30],
                    );
                    read.set_tid(tid);
                    read.set_pos(pos);
                    read.set_flags(0);
                    if let Some(c) = cb {
                        read.push_aux(b"CB", Aux::String(c)).unwrap();
                    }
                    if let Some(lid) = wi {
                        read.push_aux(b"WI", Aux::String(&lid)).unwrap();
                        read.push_aux(b"WA", Aux::String("ALT")).unwrap();
                        read.push_aux(b"WS", Aux::I32(0)).unwrap();
                    }
                    writer.write(&read).unwrap();
                }
            }
        }
        bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
        let counter = BamCounterSC {
            bam_path: path.to_str().unwrap().into(),
        };
        let bc_dict = HashMap::from([("BC1".into(), 0usize), ("BC2".into(), 1usize)]);
        let mut regions = Vec::new();
        let mut snp_idx = 0u32;
        for c in 1..=4 {
            let chrom = format!("chr{c}");
            for (pos, r, a) in [
                (100u32, "A", "G"),
                (115u32, "A", "ACG"),
                (108u32, "A", "G"),
                (50_010u32, "A", "G"),
            ] {
                regions.push(ScRegion {
                    snp_idx,
                    chrom: chrom.clone(),
                    pos,
                    ref_allele: r.into(),
                    alt_allele: a.into(),
                });
                snp_idx += 1;
            }
        }

        let (mut c1, q1) = counter
            .count_bc_alleles_impl(&regions, &bc_dict, 0, 1)
            .unwrap();
        let (mut c2, q2) = counter
            .count_bc_alleles_impl(&regions, &bc_dict, 0, 2)
            .unwrap();
        let (mut c4, q4) = counter
            .count_bc_alleles_impl(&regions, &bc_dict, 0, 4)
            .unwrap();
        c1.sort_unstable();
        c2.sort_unstable();
        c4.sort_unstable();
        assert_eq!(c1, c2);
        assert_eq!(c1, c4);
        assert_eq!(q1, q2);
        assert_eq!(q1, q4);
        // Verify r_indel (pos=70..100, WI=chr*:115:A:ACG) was captured despite fetch_start shrink!
        assert!(c1.contains(&(1, 0, 0, 1, 0)));
        assert!(c1.contains(&(3, 1, 0, 1, 0)));
    }
}
