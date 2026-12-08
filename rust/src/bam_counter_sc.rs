#![forbid(unsafe_code)]
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use rayon::prelude::*;
use rust_htslib::{bam, bam::Read as BamRead};
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::HashMap;
use std::path::Path;

use crate::bam_counter::{extract_wi_wa_call, record_ws_is_zero};
use crate::cigar_utils::find_query_position;

/// Per-cell (single-cell) BAM allele counter using rust-htslib with batched fetching.
///
/// Mirrors the bulk `BamCounter::process_chromosome_reads` structure, but produces
/// per-(SNP, barcode) allele counts instead of aggregate per-SNP counts. The Python
/// reference being mirrored is `count_bc_snp_alleles` in
/// `src/counting/count_alleles_sc.py`.
///
/// Parity invariants (must hold vs. the Python reference):
///   * per-chromosome qname dedup (a read is counted at most once per chromosome)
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

        // Parse barcode dict into a plain Rust HashMap so it can cross the GIL boundary.
        let mut bc_map: HashMap<String, usize> = HashMap::with_capacity(bc_dict.len());
        for (k, v) in bc_dict.iter() {
            let bc: String = k.extract()?;
            let idx: usize = v.extract()?;
            bc_map.insert(bc, idx);
        }

        py.detach(|| self.count_bc_alleles_impl(&rust_regions, &bc_map, min_qual, threads))
    }
}

impl BamCounterSC {
    fn count_bc_alleles_impl(
        &self,
        regions: &[ScRegion],
        bc_dict: &HashMap<String, usize>,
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
        let mut combined: ScCounts = FxHashMap::default();
        let mut qc = HashMap::new();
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

    /// Process a single chromosome SNP-major with a per-SNP narrow fetch.
    ///
    /// This is a direct mirror of the Python reference `count_bc_snp_alleles`
    /// (`src/counting/count_alleles_sc.py`):
    ///
    /// ```text
    /// read_set = set()                       # global across this chromosome
    /// for idx, pos, ref, alt in snp_list:    # SNP-major, INPUT ORDER
    ///     for read in bam.fetch(chrom, pos-1, pos):   # narrow 1bp window
    ///         if read.query_name in read_set: continue
    ///         read_bc = read.get_tag("CB") else continue
    ///         if read_bc not in bc_dict: continue
    ///         qpos = find_read_aln_pos(read, pos-1)   # matches_only semantics
    ///         if qpos is None: continue               # NO read_set insert (deletion case)
    ///         base = seq[qpos]
    ///         classify ref/alt/other; counts[(idx, bc)] += 1
    ///         read_set.add(read.query_name)           # mark seen ONLY after success
    /// ```
    ///
    /// Because the SNP loop is in input order and a qname is added to `read_set`
    /// only after a successful classification, each qname is assigned to the
    /// EARLIEST classifiable SNP across all of its alignments — identical to
    /// Python. The earlier read-major scan + per-qname best-map is no longer
    /// needed and is removed. Crucially, when `find_query_position` returns
    /// `None` (deletion / non-match), we `continue` WITHOUT inserting the qname
    /// into `seen`, so a later SNP can still classify it (byte-identity).
    ///
    /// Returns a map keyed by (snp_idx, bc_idx) -> (ref, alt, other).
    fn process_chromosome_reads(
        &self,
        chrom: &str,
        regions: &[(usize, ScRegion)],
        bc_dict: &HashMap<String, usize>,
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
        let mut barcodes: FxHashSet<String> = FxHashSet::default();

        if regions.is_empty() {
            return Ok((counts, stats.into_map()));
        }

        // Global per-chromosome qname dedup set, mirroring Python's `read_set`.
        let mut seen: FxHashSet<Vec<u8>> = FxHashSet::default();

        // Reuse ONE Record buffer across all fetches on this chromosome to avoid
        // per-read allocations. `record` persists across `bam.fetch(...)` calls.
        let mut record = bam::record::Record::new();

        let mut skipped_records: u32 = 0;
        const MAX_SKIP_WARNINGS: u32 = 5;

        // SNP-major: iterate variants in INPUT ORDER (the encounter index is the
        // stable order from Python's snp_list). `_enc_idx` is unused now because
        // earliest-SNP assignment is implied by the SNP loop order itself.
        for (_enc_idx, region) in regions.iter() {
            // region.pos is 1-based; fetch [pos-1, pos-1 + ref_len) for SNPs, and pad +-50 bp
            // for indels so soft-clipped WI/WA-tagged combinatorics reads near the indel anchor
            // are always captured and matched by exact `target_lid`.
            let start = (region.pos.saturating_sub(1)) as i64;
            let end = (start + (region.ref_allele.len().max(1) as i64)).max(region.pos as i64);
            let target_lid = format!(
                "{}:{}:{}:{}",
                chrom, region.pos, region.ref_allele, region.alt_allele
            );
            let region_is_indel = region.ref_allele.len() != 1 || region.alt_allele.len() != 1;
            let (fetch_start, fetch_end) = if region_is_indel {
                (start.saturating_sub(50), end + 50)
            } else {
                (start, end)
            };
            if let Err(e) = bam.fetch((chrom, fetch_start, fetch_end)) {
                eprintln!("[WARN] Failed to fetch {chrom}:{fetch_start}-{fetch_end}: {e}. Skipping variant.");
                continue;
            }

            // 0-based reference position used for query-position lookup.
            let target_ref_pos = start;

            while let Some(res) = bam.read(&mut record) {
                match res {
                    Ok(_) => {}
                    Err(e) => {
                        skipped_records += 1;
                        if skipped_records <= MAX_SKIP_WARNINGS {
                            eprintln!("[WARN] Skipped corrupted BAM record on {chrom}: {e}");
                        }
                        continue;
                    }
                }
                if record.is_unmapped()
                    || record.is_secondary()
                    || record.is_supplementary()
                    || record.is_duplicate()
                {
                    continue;
                }

                // Borrowed qname (&[u8], no allocation); dedup BEFORE any allocation.
                let qname = record.qname();
                // Already counted this qname at an earlier SNP on this chromosome.
                if seen.contains(qname) {
                    stats.reads_skipped_prev_counted += 1;
                    continue;
                }

                // Read the CB (cell barcode) aux tag; skip reads without one.
                // Borrowed &str (no allocation); map to index then drop the borrow.
                let cb = match record.aux(b"CB") {
                    Ok(rust_htslib::bam::record::Aux::String(s)) => s,
                    _ => {
                        stats.reads_skipped_no_barcode += 1;
                        continue;
                    }
                };
                // Map barcode -> index via bc_dict; skip barcodes not present (matches Python).
                // bc_idx is a copied usize, so the `cb`/qname borrows end here.
                let bc_idx = match bc_dict.get(cb) {
                    Some(i) => *i,
                    None => {
                        stats.reads_skipped_barcode_no_index += 1;
                        continue;
                    }
                };
                if record.seq_len() == 0 {
                    stats.reads_skipped_no_sequence += 1;
                    continue;
                }

                // Native `WI`/`WA` combinatorics tag path (handles indels + certified cluster SNVs per cell barcode):
                if let Some(call_s) = extract_wi_wa_call(&record, &target_lid) {
                    let entry = counts.entry((region.snp_idx, bc_idx)).or_insert((0, 0, 0));
                    if call_s == "REF" {
                        entry.0 += 1;
                    } else {
                        entry.1 += 1;
                    }
                    barcodes.insert(cb.to_string());
                    stats.reads_counted += 1;
                    seen.insert(record.qname().to_vec());
                    continue;
                }
                if record_ws_is_zero(&record) || region_is_indel {
                    continue;
                }

                // matches_only query-position lookup; None for deletions / non-match.
                // CRITICAL: on None we continue WITHOUT inserting into `seen`.
                let qpos = match find_query_position(&record, target_ref_pos) {
                    Some(q) => q,
                    None => {
                        stats.reads_skipped_no_aln_pos += 1;
                        continue;
                    }
                };

                let quals = record.qual();
                if min_qual > 0 && (qpos >= quals.len() || quals[qpos] < min_qual) {
                    continue;
                }

                let seq = record.seq();
                if qpos >= seq.len() {
                    stats.reads_skipped_seq_error += 1;
                    continue;
                }

                // Single-base classification via seq[qpos], mirroring Python's
                // `seq[qpos] == ref / == alt / else other`. scATAC SNPs are
                // single-base ref/alt, so this is the byte-identical path.
                let base: &[u8] = match seq[qpos] {
                    b'A' => b"A",
                    b'C' => b"C",
                    b'G' => b"G",
                    b'T' => b"T",
                    b'N' => b"N",
                    _ => b"",
                };

                let entry = counts.entry((region.snp_idx, bc_idx)).or_insert((0, 0, 0));
                if base == region.ref_allele.as_bytes() {
                    entry.0 += 1;
                } else if base == region.alt_allele.as_bytes() {
                    entry.1 += 1;
                } else {
                    entry.2 += 1;
                }

                // Mark seen ONLY after a successful classification (owning copy on success).
                barcodes.insert(cb.to_string());
                stats.reads_counted += 1;
                seen.insert(record.qname().to_vec());
            }
            stats.num_snps += 1;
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
}
