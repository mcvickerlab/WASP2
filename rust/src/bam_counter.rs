#![forbid(unsafe_code)]
use pyo3::prelude::*;
use pyo3::types::{PyList, PyTuple};
use rayon::prelude::*;
use rust_htslib::{bam, bam::ext::BamRecordExtensions, bam::record::Aux, bam::Read as BamRead};
use rustc_hash::{FxHashMap, FxHashSet};
use std::fmt::Write as FmtWrite;
use std::path::Path;

/// Maximum genomic gap (16 KiB, one BAI leaf bin) between adjacent sorted
/// variant fetch intervals to coalesce into a single BAM `fetch` stream.
pub(crate) const FETCH_CLUSTER_GAP: i64 = 16_384;

#[inline]
pub(crate) fn record_ws_is_zero(record: &bam::Record) -> bool {
    matches!(
        record.aux(b"WS"),
        Ok(Aux::I8(0) | Aux::U8(0) | Aux::I16(0) | Aux::U16(0) | Aux::I32(0) | Aux::U32(0))
    )
}

#[inline]
pub(crate) fn extract_wi_wa_call<'a>(record: &'a bam::Record, target_lid: &str) -> Option<&'a str> {
    let Ok(Aux::String(wi_s)) = record.aux(b"WI") else {
        return None;
    };
    let Ok(Aux::String(wa_s)) = record.aux(b"WA") else {
        return None;
    };
    for (lid, call_s) in wi_s.split(',').zip(wa_s.split(',')) {
        if lid == target_lid && (call_s == "REF" || call_s == "ALT") {
            return Some(call_s);
        }
    }
    None
}

#[derive(Clone, Copy)]
pub(crate) enum Allele {
    Ref,
    Alt,
    Other,
}

impl Allele {
    pub(crate) fn certified(call: &str) -> Self {
        if call == "REF" {
            Self::Ref
        } else {
            Self::Alt
        }
    }

    pub(crate) fn classify(base: &[u8], reference: &str, alternate: &str) -> Self {
        if base == reference.as_bytes() {
            Self::Ref
        } else if base == alternate.as_bytes() {
            Self::Alt
        } else {
            Self::Other
        }
    }

    pub(crate) fn count(self, totals: &mut (u32, u32, u32)) {
        match self {
            Self::Ref => totals.0 += 1,
            Self::Alt => totals.1 += 1,
            Self::Other => totals.2 += 1,
        }
    }
}

mod context;
pub(crate) use context::FragmentVote;

/// Compact owned fragment key packing `RG \0 QNAME` into a single allocation.
/// Both BAM `RG` (NUL-terminated Z aux tag) and `QNAME` never contain NUL bytes,
/// so the separator is bijective with `(rg, qname)` and enables zero-allocation
/// `&[u8]` lookups via `Borrow<[u8]>`.
pub(crate) type CompactFragmentKey = Box<[u8]>;

/// Borrowed `(read_group, query_name)` validated identically to `fragment_key`.
#[inline]
pub(crate) fn fragment_key_parts(record: &bam::Record) -> PyResult<(&str, &str)> {
    let group = match record.aux(b"RG") {
        Ok(Aux::String(group)) => group,
        _ => "",
    };
    let name = std::str::from_utf8(record.qname())
        .map_err(|_| pyo3::exceptions::PyValueError::new_err("invalid fragment identifier"))?;
    if name.is_empty() || name == "*" {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "missing fragment identifier",
        ));
    }
    Ok((group, name))
}

/// Pack `(rg, name)` into a reusable scratch buffer for zero-allocation map lookups.
#[inline]
pub(crate) fn pack_fragment_key<'a>(buf: &'a mut Vec<u8>, rg: &str, name: &str) -> &'a [u8] {
    buf.clear();
    buf.reserve(rg.len() + 1 + name.len());
    buf.extend_from_slice(rg.as_bytes());
    buf.push(0);
    buf.extend_from_slice(name.as_bytes());
    buf.as_slice()
}

/// The paired-end counter needs exactly one end bit on paired records.
/// Withhold the whole fragment at this target regardless of record order.
pub(crate) fn invalid_mate_identity(record: &bam::Record) -> bool {
    record.is_paired() && record.is_first_in_template() == record.is_last_in_template()
}

/// Direct SNVs use mapped primary alignments. Preserve the existing duplicate
/// policy for each assay and leave the SNV QC-failure policy unchanged.
pub(crate) fn snv_eligible(record: &bam::Record, single_cell: bool) -> bool {
    !record.is_unmapped()
        && !record.is_secondary()
        && !record.is_supplementary()
        && !(single_cell && record.is_duplicate())
}

/// BAM allele counter preserving archived Python SNP encounter order.
#[pyclass]
pub struct BamCounter {
    bam_path: String,
}

#[derive(Debug, Clone)]
struct Region {
    chrom: String,
    pos: u32,           // 1-based position from Python
    ref_allele: String, // Full reference allele (supports INDELs)
    alt_allele: String, // Full alternate allele (supports INDELs)
}

impl Region {
    /// Returns true if this variant is a simple SNP (single base change)
    fn is_snp(&self) -> bool {
        self.ref_allele.len() == 1 && self.alt_allele.len() == 1
    }
}

// PyO3 expands #[pymethods] into impl blocks that trigger non_local_definitions warnings;
// suppress the noise until we restructure.
#[allow(non_local_definitions)]
#[pymethods]
impl BamCounter {
    #[new]
    fn new(bam_path: String) -> PyResult<Self> {
        // Verify BAM file exists
        if !Path::new(&bam_path).exists() {
            return Err(PyErr::new::<pyo3::exceptions::PyFileNotFoundError, _>(
                format!("BAM file not found: {bam_path}"),
            ));
        }

        Ok(BamCounter { bam_path })
    }

    /// Direct, fragment-level evidence on a common reference alignment.
    /// Each site is (chrom, POS1, REF, ALT, [(left, right), ...]).
    /// Pass flanks with the focal allele removed. Both alleles are evaluated
    /// on every background. No certificate, phased focal label or truth tag is read.
    /// Returns per-site counts (REF, ALT, AMBIGUOUS, OTHER, INSUFFICIENT)
    /// and optional rows (site index, read group, query name, state, reason).
    #[pyo3(signature = (sites, min_qual=0, trace=false))]
    fn count_indels_context(
        &self,
        py: Python<'_>,
        sites: Vec<context::Site>,
        min_qual: u8,
        trace: bool,
    ) -> PyResult<context::ResultRows> {
        py.detach(|| context::count(&self.bam_path, sites, min_qual, trace))
    }

    /// Direct evidence from ordinary alignments, once per locus and fragment.
    /// An optional cell whitelist adds CB to the fragment key (no UMI collapse).
    #[pyo3(signature = (sites, barcodes=None, min_qual=0))]
    fn count_direct_fragments(
        &self,
        py: Python<'_>,
        sites: Vec<context::Site>,
        barcodes: Option<Vec<String>>,
        min_qual: u8,
    ) -> PyResult<Vec<context::CellVote>> {
        let cells = barcodes
            .map(|barcodes| {
                let mut cells = std::collections::HashMap::new();
                for (i, cb) in barcodes.into_iter().enumerate() {
                    if cb.trim().is_empty() || cells.insert(cb, i).is_some() {
                        return Err(pyo3::exceptions::PyValueError::new_err(
                            "empty or duplicate barcode",
                        ));
                    }
                }
                if cells.is_empty() {
                    return Err(pyo3::exceptions::PyValueError::new_err(
                        "empty barcode whitelist",
                    ));
                }
                Ok(cells)
            })
            .transpose()?;
        py.detach(|| context::fragments(&self.bam_path, sites, min_qual, cells.as_ref()))
    }

    /// Count alleles at variant positions (SNPs and INDELs).
    ///
    /// Args:
    ///     regions: List of (chrom, pos, ref, alt) tuples - supports both SNPs and INDELs
    ///     min_qual: Minimum base quality (default: 0 for WASP2 compatibility)
    ///     threads: Number of worker threads (default: 1). Use >1 to enable Rayon parallelism per chromosome.
    ///
    /// Returns:
    ///     List of (ref_count, alt_count, other_count) tuples
    #[pyo3(signature = (regions, min_qual=0, threads=1))]
    fn count_alleles(
        &self,
        py: Python<'_>,
        regions: &Bound<'_, PyList>,
        min_qual: u8,
        threads: usize,
    ) -> PyResult<Vec<(u32, u32, u32)>> {
        // Parse Python regions (supports both SNPs and INDELs)
        let mut rust_regions = Vec::new();
        for item in regions.iter() {
            let tuple = item.cast::<PyTuple>()?;
            let chrom: String = tuple.get_item(0)?.extract()?;
            let pos: u32 = tuple.get_item(1)?.extract()?;
            let ref_allele: String = tuple.get_item(2)?.extract()?;
            let alt_allele: String = tuple.get_item(3)?.extract()?;

            // Validate alleles are non-empty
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

            rust_regions.push(Region {
                chrom,
                pos,
                ref_allele,
                alt_allele,
            });
        }

        // Release GIL for parallel processing
        py.detach(|| self.count_alleles_impl(&rust_regions, min_qual, threads))
    }
}

impl BamCounter {
    fn count_alleles_impl(
        &self,
        regions: &[Region],
        min_qual: u8,
        threads: usize,
    ) -> PyResult<Vec<(u32, u32, u32)>> {
        // Initialize results
        let mut results = vec![(0u32, 0u32, 0u32); regions.len()];

        // Group regions by chromosome while preserving encounter order
        let grouped = self.group_regions_by_chrom(regions);
        let debug_sites = parse_debug_sites();

        // Process chromosomes in parallel if threads > 1
        if threads > 1 {
            crate::combinatorics_cli::shared_rayon_pool(threads)
                .map_err(PyErr::new::<pyo3::exceptions::PyRuntimeError, _>)?
                .install(|| {
                    // Process chromosomes in parallel
                    let partial_results: Result<Vec<_>, _> = grouped
                        .par_iter()
                        .map(|(chrom, chrom_regions)| {
                            self.process_chromosome_reads(
                                chrom,
                                chrom_regions,
                                min_qual,
                                &debug_sites,
                            )
                        })
                        .collect();

                    // Merge results
                    for partial in partial_results? {
                        for (idx, (r, a, o)) in partial {
                            let entry = &mut results[idx];
                            entry.0 += r;
                            entry.1 += a;
                            entry.2 += o;
                        }
                    }
                    Ok::<(), PyErr>(())
                })?;
        } else {
            // Single-threaded path
            for (chrom, chrom_regions) in grouped {
                let partial =
                    self.process_chromosome_reads(&chrom, &chrom_regions, min_qual, &debug_sites)?;
                for (idx, (r, a, o)) in partial {
                    let entry = &mut results[idx];
                    entry.0 += r;
                    entry.1 += a;
                    entry.2 += o;
                }
            }
        }

        Ok(results)
    }

    /// Process a single chromosome by scanning reads once, honoring encounter order per read
    fn process_chromosome_reads(
        &self,
        chrom: &str,
        regions: &[(usize, Region)],
        min_qual: u8,
        debug_sites: &FxHashMap<(String, u32), usize>,
    ) -> PyResult<FxHashMap<usize, (u32, u32, u32)>> {
        if regions.iter().all(|(_, region)| region.is_snp()) {
            return self.process_chromosome_snps(chrom, regions, min_qual, debug_sites);
        }
        let mut bam = bam::IndexedReader::from_path(&self.bam_path).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open BAM: {e}"))
        })?;
        let has_comb_provenance = std::str::from_utf8(bam.header().as_bytes())
            .is_ok_and(|h| h.contains("wasp2_combinatorics_provenance:"));

        let mut seen_reads: FxHashSet<Box<[u8]>> = FxHashSet::default();
        let total_variants: usize = regions.len();
        let mut counts: FxHashMap<usize, (u32, u32, u32)> = FxHashMap::default();
        counts.reserve(total_variants);

        if regions.is_empty() {
            return Ok(counts);
        }

        // Track skipped records for logging (prevents silent failures)
        let mut skipped_records: u32 = 0;
        const MAX_SKIP_WARNINGS: u32 = 5;

        // Build sorted unique-position table keeping the earliest encounter index per position
        // among non-WI eligible variants.
        let mut best_by_pos: FxHashMap<u32, (usize, &Region)> = FxHashMap::default();
        let mut min_pos: u32 = u32::MAX;
        let mut max_pos: u32 = 0;
        let mut all_non_snp = true;
        for (idx, region) in regions.iter() {
            if region.is_snp() {
                all_non_snp = false;
            }
            if region.pos < min_pos {
                min_pos = region.pos;
            }
            if region.pos > max_pos {
                max_pos = region.pos;
            }
            if !has_comb_provenance || region.is_snp() {
                best_by_pos
                    .entry(region.pos)
                    .and_modify(|e| {
                        if *idx < e.0 {
                            *e = (*idx, region);
                        }
                    })
                    .or_insert((*idx, region));
            }
        }
        let mut sorted_variants: Vec<(u32, usize, &Region)> = best_by_pos
            .into_iter()
            .map(|(pos1, (enc_idx, region))| (pos1, enc_idx, region))
            .collect();
        sorted_variants.sort_unstable_by_key(|&(pos1, _, _)| pos1);

        // Lazily build `lid -> min(enc_idx)` on first WI-tagged read to avoid O(reads * regions)
        // `format!` loops when WI/WA combinatorics tags are present.
        let mut lid_to_enc: Option<FxHashMap<String, usize>> = None;

        // Fetch the span covering all variants on this chromosome
        let start = if min_pos == 0 {
            0
        } else {
            (min_pos - 1) as i64
        };
        let end = max_pos.saturating_add(1) as i64;
        if let Err(e) = bam.fetch((chrom, start, end)) {
            eprintln!(
                "[WARN] Failed to fetch {}:{}-{}: {}. Skipping {} variants.",
                chrom,
                start,
                end,
                e,
                regions.len()
            );
            return Ok(counts);
        }

        let has_debug = !debug_sites.is_empty();
        let mut record = bam::Record::new();
        let mut indel_buf: Vec<u8> = Vec::with_capacity(64);

        // For each read, assign to the earliest variant in encounter order that it overlaps
        while let Some(res) = bam.read(&mut record) {
            if let Err(e) = res {
                skipped_records += 1;
                if skipped_records <= MAX_SKIP_WARNINGS {
                    eprintln!("[WARN] Skipped corrupted BAM record on {chrom}: {e}");
                }
                continue;
            }
            if record.is_unmapped() {
                continue;
            }
            let qname_bytes = record.qname();
            if seen_reads.contains(qname_bytes) {
                continue;
            }

            // Native `WI`/`WA` combinatorics tag fast path:
            if let Ok(Aux::String(wi_s)) = record.aux(b"WI") {
                if let Ok(Aux::String(wa_s)) = record.aux(b"WA") {
                    let lid_map = lid_to_enc.get_or_insert_with(|| {
                        let mut map = FxHashMap::default();
                        map.reserve(regions.len());
                        for (enc_idx, region) in regions.iter() {
                            let lid = format!(
                                "{}:{}:{}:{}",
                                chrom, region.pos, region.ref_allele, region.alt_allele
                            );
                            map.entry(lid)
                                .and_modify(|prev| {
                                    if *enc_idx < *prev {
                                        *prev = *enc_idx;
                                    }
                                })
                                .or_insert(*enc_idx);
                        }
                        map
                    });
                    let mut best_cert: Option<(usize, &str)> = None;
                    for (lid, call_s) in wi_s.split(',').zip(wa_s.split(',')) {
                        if call_s == "REF" || call_s == "ALT" {
                            if let Some(&enc_idx) = lid_map.get(lid) {
                                if best_cert.is_none_or(|(b_idx, _)| enc_idx < b_idx) {
                                    best_cert = Some((enc_idx, call_s));
                                }
                            }
                        }
                    }
                    if let Some((enc_idx, call_s)) = best_cert {
                        let entry_counts = counts.entry(enc_idx).or_insert((0, 0, 0));
                        if call_s == "REF" {
                            entry_counts.0 += 1;
                        } else {
                            entry_counts.1 += 1;
                        }
                        seen_reads.insert(Box::from(qname_bytes));
                    }
                }
                continue;
            }
            if record_ws_is_zero(&record) {
                continue;
            }
            if has_comb_provenance && all_non_snp {
                continue;
            }
            if sorted_variants.is_empty() {
                continue;
            }

            // Find earliest-overlap variant by encounter index via O(cigar_ops + k) merge walk
            // against sorted variant positions instead of base-by-base `aligned_pairs()`.
            let mut rpos = record.pos();
            let mut cur_qpos: usize = 0;
            let start_pos1 = if rpos < 0 {
                1u32
            } else {
                (rpos as u32).saturating_add(1)
            };
            let mut var_idx = sorted_variants.partition_point(|&(p, _, _)| p < start_pos1);
            if var_idx >= sorted_variants.len() {
                continue;
            }

            let mut best: Option<(usize, &Region, usize, u32)> = None; // (encounter_idx, region, qpos, pos1)
            for &raw in record.raw_cigar() {
                let len = (raw >> 4) as usize;
                match raw & 0b1111 {
                    0 | 7 | 8 => {
                        let block_end = rpos + len as i64;
                        while var_idx < sorted_variants.len() {
                            let (pos1, enc_idx, region) = sorted_variants[var_idx];
                            let vpos0 = i64::from(pos1) - 1;
                            if vpos0 >= block_end {
                                break;
                            }
                            if vpos0 >= rpos
                                && vpos0 >= 0
                                && best.is_none_or(|(best_idx, _, _, _)| enc_idx < best_idx)
                            {
                                let qpos = cur_qpos + (vpos0 - rpos) as usize;
                                best = Some((enc_idx, region, qpos, pos1));
                            }
                            var_idx += 1;
                        }
                        cur_qpos += len;
                        rpos = block_end;
                        if var_idx >= sorted_variants.len() {
                            break;
                        }
                    }
                    1 | 4 => {
                        cur_qpos += len;
                    }
                    2 | 3 => {
                        rpos += len as i64;
                        while var_idx < sorted_variants.len()
                            && i64::from(sorted_variants[var_idx].0) - 1 < rpos
                        {
                            var_idx += 1;
                        }
                        if var_idx >= sorted_variants.len() {
                            break;
                        }
                    }
                    _ => {}
                }
            }

            if let Some((enc_idx, region, qpos, pos1)) = best {
                let quals = record.qual();
                if min_qual > 0 && (qpos >= quals.len() || quals[qpos] < min_qual) {
                    continue;
                }

                let entry_counts = counts.entry(enc_idx).or_insert((0, 0, 0));
                let read_allele_bytes: &[u8] = if region.is_snp() {
                    let base = record.seq()[qpos];
                    if !matches!(base, b'A' | b'C' | b'G' | b'T' | b'N') {
                        continue;
                    }
                    indel_buf.clear();
                    indel_buf.push(base);
                    &indel_buf
                } else {
                    let seq = record.seq();
                    let seq_len = seq.len();
                    if qpos >= seq_len {
                        continue;
                    }
                    let max_allele_len =
                        std::cmp::max(region.ref_allele.len(), region.alt_allele.len());
                    let end_pos = std::cmp::min(qpos + max_allele_len, seq_len);
                    indel_buf.clear();
                    for i in qpos..end_pos {
                        let base = match seq[i] {
                            b'A' => b'A',
                            b'C' => b'C',
                            b'G' => b'G',
                            b'T' => b'T',
                            _ => b'N',
                        };
                        indel_buf.push(base);
                    }
                    &indel_buf
                };

                let ref_bytes = region.ref_allele.as_bytes();
                let alt_bytes = region.alt_allele.as_bytes();
                if read_allele_bytes == ref_bytes {
                    entry_counts.0 += 1;
                } else if read_allele_bytes == alt_bytes {
                    entry_counts.1 += 1;
                } else if region.is_snp() {
                    entry_counts.2 += 1;
                } else if read_allele_bytes.starts_with(ref_bytes) {
                    entry_counts.0 += 1;
                } else if read_allele_bytes.starts_with(alt_bytes) {
                    entry_counts.1 += 1;
                } else {
                    entry_counts.2 += 1;
                }
                seen_reads.insert(Box::from(qname_bytes));

                if has_debug {
                    if let Some(limit) = debug_sites.get(&(chrom.to_string(), pos1)) {
                        if *limit > 0
                            && entry_counts.0 + entry_counts.1 + entry_counts.2 <= *limit as u32
                        {
                            eprintln!(
                                "[DEBUG VARIANT] {}:{} read={} flags(unmap/sec/supp/dup)={}/{}/{}/{} qpos={} read_seq={} -> idx={} ref={} alt={} snp={}",
                                chrom,
                                pos1,
                                String::from_utf8_lossy(qname_bytes),
                                record.is_unmapped(),
                                record.is_secondary(),
                                record.is_supplementary(),
                                record.is_duplicate(),
                                qpos,
                                String::from_utf8_lossy(read_allele_bytes),
                                enc_idx,
                                region.ref_allele,
                                region.alt_allele,
                                region.is_snp()
                            );
                        }
                    }
                }
            }
        }

        // Log summary if records were skipped (prevents silent data loss)
        if skipped_records > 0 {
            eprintln!(
                "[WARN] Skipped {} corrupted BAM record(s) on {} (shown first {})",
                skipped_records,
                chrom,
                MAX_SKIP_WARNINGS.min(skipped_records)
            );
        }

        Ok(counts)
    }

    /// SNP order takes priority over BAM order. Resolve mates at the first usable site.
    /// The seen-fragment set includes mates and persists across all SNPs on a chromosome.
    ///
    /// Coalesces monotonically ordered nearby SNPs (gap <= 16 KiB) into a single BAM fetch
    /// with a sliding active record window that preserves exact BAM record order and
    /// `htslib::bam_endpos` overlap semantics.
    fn process_chromosome_snps(
        &self,
        chrom: &str,
        regions: &[(usize, Region)],
        min_qual: u8,
        debug_sites: &FxHashMap<(String, u32), usize>,
    ) -> PyResult<FxHashMap<usize, (u32, u32, u32)>> {
        let mut bam = bam::IndexedReader::from_path(&self.bam_path).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open BAM: {e}"))
        })?;
        let mut seen_reads: FxHashSet<CompactFragmentKey> = FxHashSet::default();
        let mut counts: FxHashMap<usize, (u32, u32, u32)> = FxHashMap::default();
        counts.reserve(regions.len());
        if regions.is_empty() {
            return Ok(counts);
        }

        let has_debug = !debug_sites.is_empty();
        let tid = bam.header().tid(chrom.as_bytes());
        let mut votes: FxHashMap<CompactFragmentKey, FragmentVote> = FxHashMap::default();
        let mut key_buf: Vec<u8> = Vec::with_capacity(96);
        let mut lid_buf: String = String::with_capacity(64);
        let mut active: Vec<(i64, bam::Record)> = Vec::new();
        let mut next_active: Vec<(i64, bam::Record)> = Vec::new();
        let mut free_records: Vec<bam::Record> = Vec::new();

        let mut cursor = 0usize;
        while cursor < regions.len() {
            let first_region = &regions[cursor].1;
            let first_target = first_region.pos.checked_sub(1).ok_or_else(|| {
                PyErr::new::<pyo3::exceptions::PyValueError, _>("SNP positions must be one-based")
            })?;
            let Some(tid_u32) = tid else {
                eprintln!(
                    "[WARN] Failed to fetch {chrom}:{}: unknown reference sequence. Skipping remaining SNPs.",
                    first_region.pos
                );
                break;
            };

            let first_start = i64::from(first_target);
            let mut prev_start = first_start;
            let mut cluster_end = i64::from(first_region.pos);
            let mut cluster_hi = cursor + 1;
            while cluster_hi < regions.len() {
                let next_pos = regions[cluster_hi].1.pos;
                if next_pos == 0 {
                    break;
                }
                let next_start = i64::from(next_pos - 1);
                let next_end = i64::from(next_pos);
                if next_start < prev_start || next_start > cluster_end + FETCH_CLUSTER_GAP {
                    break;
                }
                prev_start = next_start;
                cluster_end = cluster_end.max(next_end);
                cluster_hi += 1;
            }

            if let Err(e) = bam.fetch((tid_u32, first_start, cluster_end)) {
                eprintln!(
                    "[WARN] Failed to fetch {chrom}:{}: {e}. Skipping remaining SNPs.",
                    first_region.pos
                );
                break;
            }

            let mut pending: Option<(i64, bam::Record)> = None;
            let mut eof = false;

            for (idx, region) in &regions[cursor..cluster_hi] {
                let target = region.pos - 1;
                let fetch_start = i64::from(target);
                let fetch_end = i64::from(region.pos);

                // Evict records that cannot overlap this or any later SNP in the cluster,
                // preserving exact BAM coordinate order.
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
                                if !snv_eligible(&rec, false) {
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
                                return Err(PyErr::new::<pyo3::exceptions::PyIOError, _>(format!(
                                    "Failed to read BAM: {e}"
                                )));
                            }
                            None => {
                                eof = true;
                                free_records.push(rec);
                                break;
                            }
                        }
                    }
                }

                votes.clear();
                let mut lid_ready = false;
                let debug_limit = if has_debug {
                    debug_sites
                        .get(&(chrom.to_string(), region.pos))
                        .copied()
                        .unwrap_or(0)
                } else {
                    0
                };

                for (_, record) in &active {
                    if record.pos() >= fetch_end {
                        break;
                    }
                    let (rg, name) = fragment_key_parts(record)?;
                    let key_slice = pack_fragment_key(&mut key_buf, rg, name);
                    if seen_reads.contains(key_slice) {
                        continue;
                    }
                    if invalid_mate_identity(record) {
                        if let Some(slot) = votes.get_mut(key_slice) {
                            *slot = FragmentVote::invalid_mate();
                        } else {
                            votes.insert(Box::from(key_slice), FragmentVote::invalid_mate());
                        }
                        continue;
                    }
                    let allele = if record_ws_is_zero(record) {
                        if !lid_ready {
                            lid_buf.clear();
                            let _ = write!(
                                &mut lid_buf,
                                "{chrom}:{}:{}:{}",
                                region.pos, region.ref_allele, region.alt_allele
                            );
                            lid_ready = true;
                        }
                        let Some(call) = extract_wi_wa_call(record, &lid_buf) else {
                            continue;
                        };
                        Allele::certified(call)
                    } else {
                        let Some(base) = get_base_at_position(record, target, min_qual) else {
                            continue;
                        };
                        if debug_limit > 0
                            && votes.len() < debug_limit
                            && !votes.contains_key(key_slice)
                        {
                            eprintln!(
                                "[DEBUG VARIANT] {chrom}:{} read={} -> idx={idx} base={base}",
                                region.pos,
                                String::from_utf8_lossy(record.qname())
                            );
                        }
                        Allele::classify(&[base as u8], &region.ref_allele, &region.alt_allele)
                    };
                    if let Some(vote) = votes.get_mut(key_slice) {
                        vote.observe(allele);
                    } else {
                        votes.insert(Box::from(key_slice), FragmentVote::new(allele));
                    }
                }

                let mut site_counts = (0u32, 0u32, 0u32);
                for (name, vote) in votes.drain() {
                    if vote.has_invalid_mate() {
                        continue;
                    }
                    // Conflicts consume the same first-site assignment as agreements.
                    seen_reads.insert(name);
                    if let Some(allele) = vote.resolve() {
                        allele.count(&mut site_counts);
                    }
                }
                counts.insert(*idx, site_counts);
            }

            for (_, rec) in active.drain(..) {
                free_records.push(rec);
            }
            if let Some((_, rec)) = pending.take() {
                free_records.push(rec);
            }
            cursor = cluster_hi;
        }
        Ok(counts)
    }

    /// Group regions by chromosome while preserving encounter order
    fn group_regions_by_chrom(&self, regions: &[Region]) -> Vec<(String, Vec<(usize, Region)>)> {
        let mut grouped: Vec<Vec<(usize, Region)>> = Vec::new();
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

/// Get base at genomic position, accounting for CIGAR operations via zero-alloc raw CIGAR walk.
/// Matches WASP2 behavior: NO quality filtering by default.
#[inline]
fn get_base_at_position(
    record: &bam::Record,
    target_pos: u32, // 0-based genomic position
    min_qual: u8,
) -> Option<char> {
    let qpos = crate::cigar_utils::find_query_position(record, i64::from(target_pos))?;
    let seq = record.seq();
    if qpos >= seq.len() {
        return None;
    }
    if min_qual > 0 {
        let qual = record.qual();
        if qual[qpos] == 255 || qual[qpos] < min_qual {
            return None;
        }
    }
    Some(char::from(seq[qpos]))
}

/// Parse optional debug sites from env var WASP2_DEBUG_SNP (format: chr:pos or chr:pos:limit, comma-separated)
fn parse_debug_sites() -> FxHashMap<(String, u32), usize> {
    let mut map = FxHashMap::default();
    if let Ok(val) = std::env::var("WASP2_DEBUG_SNP") {
        for tok in val.split(',') {
            let tok = tok.trim();
            if tok.is_empty() {
                continue;
            }
            let parts: Vec<&str> = tok.split(':').collect();
            if parts.len() < 2 {
                continue;
            }
            let chrom = parts[0].to_string();
            if let Ok(pos) = parts[1].parse::<u32>() {
                let limit = if parts.len() >= 3 {
                    parts[2].parse::<usize>().unwrap_or(10)
                } else {
                    10
                };
                map.insert((chrom, pos), limit);
            }
        }
    }
    map
}

/// Pure-Rust streaming `<wasp_filt.bam>` harvester for `wasp2-count count-variants --variants {indel, joint}`.
/// Preserves 100% bit-identical semantics to `combinatorics_indels.py` lines 2154-2197:
/// 1. Extracts `(locus_id, qname, call, is_1a)` from `WI`/`WA`/`WC` tags on primary mapped records,
/// 2. Extracts `(locus_id, qname, call)` for pure-SNV sites (`WS != 0`) via direct CIGAR `M/=/X` walk.
#[pyfunction]
#[pyo3(signature = (bam_path, valid_target_lids, pure_snvs, is_joint=false, threads=1))]
pub fn harvest_combinatorics_bam_tags_py(
    py: Python<'_>,
    bam_path: &str,
    valid_target_lids: Vec<String>,
    pure_snvs: Vec<(String, u32, String, String, String)>,
    is_joint: bool,
    threads: usize,
) -> PyResult<(
    Vec<(String, String, String, bool)>,
    Vec<(String, String, String)>,
)> {
    let mut unique_valid_lids: Vec<String> = Vec::with_capacity(valid_target_lids.len());
    let mut valid_lid_to_idx: FxHashMap<String, usize> = FxHashMap::default();
    valid_lid_to_idx.reserve(valid_target_lids.len());
    for lid in valid_target_lids {
        let next_idx = unique_valid_lids.len();
        if let std::collections::hash_map::Entry::Vacant(slot) = valid_lid_to_idx.entry(lid) {
            unique_valid_lids.push(slot.key().clone());
            slot.insert(next_idx);
        }
    }
    let bam_s = bam_path.to_string();

    py.detach(|| -> PyResult<_> {
        let mut reader = bam::Reader::from_path(&bam_s).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open BAM {bam_s}: {e}"))
        })?;
        let bgzf_t = threads.clamp(1, 4);
        if bgzf_t > 1 {
            let _ = reader.set_threads(bgzf_t);
        }

        // Build per-tid sorted `(pos1, snv_idx)` vectors for O(cigar_ops + k) merge walks,
        // preserving last-write-wins semantics on duplicate `(tid, pos1)`.
        let mut snv_meta: Vec<(String, u8, u8)> = Vec::new();
        let mut snvs_by_tid: FxHashMap<i32, Vec<(u32, usize)>> = FxHashMap::default();
        if is_joint && !pure_snvs.is_empty() {
            let hdr = reader.header().clone();
            let mut raw_by_tid: FxHashMap<i32, FxHashMap<u32, (String, u8, u8)>> =
                FxHashMap::default();
            for (ch, pos1, lid, ref_s, alt_s) in pure_snvs {
                if let Some(tid_u32) = hdr.tid(ch.as_bytes()) {
                    if let (Some(&rb), Some(&ab)) =
                        (ref_s.as_bytes().first(), alt_s.as_bytes().first())
                    {
                        raw_by_tid.entry(tid_u32 as i32).or_default().insert(
                            pos1,
                            (lid, rb.to_ascii_uppercase(), ab.to_ascii_uppercase()),
                        );
                    }
                }
            }
            for (tid, pos_map) in raw_by_tid {
                let mut entries: Vec<(u32, usize)> = Vec::with_capacity(pos_map.len());
                for (pos1, meta) in pos_map {
                    let idx = snv_meta.len();
                    snv_meta.push(meta);
                    entries.push((pos1, idx));
                }
                entries.sort_unstable_by_key(|&(pos1, _)| pos1);
                snvs_by_tid.insert(tid, entries);
            }
        }

        let mut certified: Vec<FxHashMap<Box<str>, (bool, bool)>> = (0..unique_valid_lids.len())
            .map(|_| FxHashMap::default())
            .collect();
        let mut pure_snv_calls: Vec<FxHashMap<Box<str>, bool>> =
            (0..snv_meta.len()).map(|_| FxHashMap::default()).collect();
        let mut record = bam::Record::new();

        while let Some(res) = reader.read(&mut record) {
            let () = res.map_err(|e| {
                PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed reading BAM: {e}"))
            })?;
            if record.is_unmapped() || record.is_secondary() || record.is_supplementary() {
                continue;
            }
            let qn_bytes = record.qname();
            if qn_bytes.is_empty() {
                continue;
            }
            let Ok(qn_str) = std::str::from_utf8(qn_bytes) else {
                continue;
            };

            if !valid_lid_to_idx.is_empty() {
                if let (Ok(Aux::String(wi_s)), Ok(Aux::String(wa_s))) =
                    (record.aux(b"WI"), record.aux(b"WA"))
                {
                    if let Ok(Aux::String(wc_s)) = record.aux(b"WC") {
                        for ((lid, call_s), c1a_s) in
                            wi_s.split(',').zip(wa_s.split(',')).zip(wc_s.split(','))
                        {
                            if call_s == "REF" || call_s == "ALT" {
                                if let Some(&lid_idx) = valid_lid_to_idx.get(lid) {
                                    let is_alt = call_s == "ALT";
                                    let is_1a = c1a_s == "1";
                                    let map = &mut certified[lid_idx];
                                    if let Some(entry) = map.get_mut(qn_str) {
                                        entry.1 = entry.1 || is_1a;
                                    } else {
                                        map.insert(Box::from(qn_str), (is_alt, is_1a));
                                    }
                                }
                            }
                        }
                    } else {
                        for (lid, call_s) in wi_s.split(',').zip(wa_s.split(',')) {
                            if call_s == "REF" || call_s == "ALT" {
                                if let Some(&lid_idx) = valid_lid_to_idx.get(lid) {
                                    let is_alt = call_s == "ALT";
                                    let map = &mut certified[lid_idx];
                                    if !map.contains_key(qn_str) {
                                        map.insert(Box::from(qn_str), (is_alt, false));
                                    }
                                }
                            }
                        }
                    }
                }
            }

            if is_joint
                && !snvs_by_tid.is_empty()
                && record.tid() >= 0
                && record.seq_len() > 0
                && !record_ws_is_zero(&record)
            {
                if let Some(tid_snvs) = snvs_by_tid.get(&record.tid()) {
                    let mut rpos0: u32 = record.pos().max(0) as u32;
                    let mut snv_cursor = tid_snvs.partition_point(|&(p, _)| p < rpos0 + 1);
                    if snv_cursor < tid_snvs.len() {
                        let seq = record.seq();
                        let mut qpos: usize = 0;
                        for &raw in record.raw_cigar() {
                            let len = raw >> 4;
                            match raw & 0b1111 {
                                0 | 7 | 8 => {
                                    let block_end1 = rpos0 + len;
                                    while snv_cursor < tid_snvs.len() {
                                        let (pos1, snv_idx) = tid_snvs[snv_cursor];
                                        if pos1 > block_end1 {
                                            break;
                                        }
                                        let step = pos1 - rpos0 - 1;
                                        let (_, rb, ab) = snv_meta[snv_idx];
                                        let base = seq[qpos + step as usize].to_ascii_uppercase();
                                        if base == rb || base == ab {
                                            let map = &mut pure_snv_calls[snv_idx];
                                            if !map.contains_key(qn_str) {
                                                map.insert(Box::from(qn_str), base == ab);
                                            }
                                        }
                                        snv_cursor += 1;
                                    }
                                    qpos += len as usize;
                                    rpos0 = block_end1;
                                    if snv_cursor >= tid_snvs.len() {
                                        break;
                                    }
                                }
                                1 | 4 => {
                                    qpos += len as usize;
                                }
                                2 | 3 => {
                                    rpos0 += len;
                                    while snv_cursor < tid_snvs.len()
                                        && tid_snvs[snv_cursor].0 <= rpos0
                                    {
                                        snv_cursor += 1;
                                    }
                                    if snv_cursor >= tid_snvs.len() {
                                        break;
                                    }
                                }
                                _ => {}
                            }
                        }
                    }
                }
            }
        }

        let cert_total: usize = certified.iter().map(FxHashMap::len).sum();
        let mut cert_out: Vec<(String, String, String, bool)> = Vec::with_capacity(cert_total);
        for (lid, map) in unique_valid_lids.into_iter().zip(certified) {
            for (qn, (is_alt, is_1a)) in map {
                cert_out.push((
                    lid.clone(),
                    qn.into_string(),
                    if is_alt {
                        "ALT".to_string()
                    } else {
                        "REF".to_string()
                    },
                    is_1a,
                ));
            }
        }
        cert_out.sort_unstable();

        let snv_total: usize = pure_snv_calls.iter().map(FxHashMap::len).sum();
        let mut snv_out: Vec<(String, String, String)> = Vec::with_capacity(snv_total);
        for ((lid, _, _), map) in snv_meta.into_iter().zip(pure_snv_calls) {
            for (qn, is_alt) in map {
                snv_out.push((
                    lid.clone(),
                    qn.into_string(),
                    if is_alt {
                        "ALT".to_string()
                    } else {
                        "REF".to_string()
                    },
                ));
            }
        }
        snv_out.sort_unstable();

        Ok((cert_out, snv_out))
    })
}
#[cfg(test)]
mod tests {
    use super::{harvest_combinatorics_bam_tags_py, BamCounter, Region};

    #[test]
    fn wi_wa_and_ws0_tags_counted_accurately_in_bam_counter() {
        use rust_htslib::bam::{
            self,
            record::{Aux, Cigar, CigarString},
        };
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("wi_test.bam");
        let mut header = bam::Header::new();
        header.push_record(
            bam::header::HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "chr1")
                .push_tag(b"LN", 1000),
        );
        header.push_comment(
            b"wasp2_combinatorics_provenance:{\"schema\":\"wasp2.combinatorics.bundle.v1\"}",
        );
        {
            let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
            // Record 1: Indel-certified ALT read (`WI=chr1:101:A:ACGTACGT`, `WA=ALT`, `WS=0`) overlapping an uncertified SNP at 105:
            let mut r1 = bam::Record::new();
            r1.set(
                b"frag_alt",
                Some(&CigarString(vec![Cigar::Match(30)])),
                &[b'A'; 30],
                &[35; 30],
            );
            r1.set_tid(0);
            r1.set_pos(95);
            r1.set_flags(0);
            r1.push_aux(b"WI", Aux::String("chr1:101:A:ACGTACGT"))
                .unwrap();
            r1.push_aux(b"WA", Aux::String("ALT")).unwrap();
            r1.push_aux(b"WC", Aux::String("1")).unwrap();
            r1.push_aux(b"WS", Aux::I32(0)).unwrap();
            writer.write(&r1).unwrap();

            // Record 2: Pure SNV read at 105 (`G` = ALT, no `WS` tag):
            let mut seq2 = [b'A'; 30];
            seq2[9] = b'G'; // pos0 = 95 + 9 = 104 -> pos1 = 105
            let mut r2 = bam::Record::new();
            r2.set(
                b"frag_snv",
                Some(&CigarString(vec![Cigar::Match(30)])),
                &seq2,
                &[35; 30],
            );
            r2.set_tid(0);
            r2.set_pos(95);
            r2.set_flags(0);
            writer.write(&r2).unwrap();
        }
        bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
        let counter = BamCounter {
            bam_path: path.to_str().unwrap().into(),
        };
        // Indel counting via WI/WA:
        let indel_res = counter
            .count_alleles_impl(
                &[Region {
                    chrom: "chr1".into(),
                    pos: 101,
                    ref_allele: "A".into(),
                    alt_allele: "ACGTACGT".into(),
                }],
                0,
                1,
            )
            .unwrap();
        assert_eq!(indel_res, vec![(0, 1, 0)]);

        // Pure SNP counting skips `WS:i:0` uncertified cluster SNPs while counting `frag_snv`:
        let snp_res = counter
            .count_alleles_impl(
                &[Region {
                    chrom: "chr1".into(),
                    pos: 105,
                    ref_allele: "A".into(),
                    alt_allele: "G".into(),
                }],
                0,
                1,
            )
            .unwrap();
        assert_eq!(snp_res, vec![(0, 1, 0)]);
        let _ = harvest_combinatorics_bam_tags_py;
    }

    #[test]
    fn groups_regions_by_chrom_preserving_order() {
        let counter = BamCounter {
            bam_path: "dummy.bam".to_string(),
        };
        let regions = vec![
            Region {
                chrom: "chr1".into(),
                pos: 10,
                ref_allele: "A".into(),
                alt_allele: "G".into(),
            },
            Region {
                chrom: "chr1".into(),
                pos: 20,
                ref_allele: "C".into(),
                alt_allele: "T".into(),
            },
            Region {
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
        // Order preserved
        assert_eq!(grouped[0].1[0].1.pos, 10);
        assert_eq!(grouped[0].1[1].1.pos, 20);
    }

    #[test]
    fn bulk_snp_and_mixed_counters_are_thread_invariant_across_clusters_and_edge_cases() {
        use rust_htslib::bam::{
            self,
            record::{Aux, Cigar, CigarString},
        };

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("edge_bulk.bam");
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
            let mut write_rec = |tid: i32,
                                 pos: i64,
                                 qname: &[u8],
                                 flag: u16,
                                 cigar: Vec<Cigar>,
                                 seq: &[u8],
                                 rg: Option<&str>,
                                 wi_wa: Option<(&str, &str)>| {
                let mut r = bam::Record::new();
                r.set(
                    qname,
                    Some(&CigarString(cigar)),
                    seq,
                    &vec![35u8; seq.len()],
                );
                r.set_tid(tid);
                r.set_pos(pos);
                r.set_flags(flag);
                if let Some(g) = rg {
                    r.push_aux(b"RG", Aux::String(g)).unwrap();
                }
                if let Some((wi, wa)) = wi_wa {
                    r.push_aux(b"WI", Aux::String(wi)).unwrap();
                    r.push_aux(b"WA", Aux::String(wa)).unwrap();
                    r.push_aux(b"WS", Aux::I32(0)).unwrap();
                }
                writer.write(&r).unwrap();
            };

            for tid in 0..4i32 {
                // Cluster 1 (dense SNPs at 105, 115, 130):
                // Read pair with same qname in two different RGs -> counted independently!
                let mut seq_alt = [b'A'; 40];
                seq_alt[10] = b'G'; // pos0 = 94 + 10 = 104 -> pos1 = 105
                write_rec(
                    tid,
                    94,
                    b"shared_q",
                    99,
                    vec![Cigar::Match(40)],
                    &seq_alt,
                    Some("RG1"),
                    None,
                );
                write_rec(
                    tid,
                    94,
                    b"shared_q",
                    99,
                    vec![Cigar::Match(40)],
                    &[b'A'; 40],
                    Some("RG2"),
                    None,
                );
                // Conflicting mates (REF + ALT) at pos1=105 -> consumes fragment, 0 counts at 105 & 115
                write_rec(
                    tid,
                    94,
                    b"conflict_q",
                    99,
                    vec![Cigar::Match(40)],
                    &[b'A'; 40],
                    None,
                    None,
                );
                write_rec(
                    tid,
                    94,
                    b"conflict_q",
                    147,
                    vec![Cigar::Match(40)],
                    &seq_alt,
                    None,
                    None,
                );
                // Invalid mate identity (both first+last bits set = 193) -> withheld, does NOT consume
                write_rec(
                    tid,
                    94,
                    b"badmate_q",
                    193,
                    vec![Cigar::Match(40)],
                    &[b'A'; 40],
                    None,
                    None,
                );
                // Deletion over pos1=105, falls through to pos1=115!
                write_rec(
                    tid,
                    94,
                    b"del_fallthrough",
                    0,
                    vec![Cigar::Match(10), Cigar::Del(2), Cigar::Match(28)],
                    &[b'A'; 38],
                    None,
                    None,
                );
                // Certified WI/WA read with WS=0 at pos1=130
                let lid = format!("chr{}:130:A:G", tid + 1);
                write_rec(
                    tid,
                    120,
                    b"cert_q",
                    0,
                    vec![Cigar::Match(30)],
                    &[b'A'; 30],
                    None,
                    Some((&lid, "ALT")),
                );
                // Cluster 2 (>16 KiB away at pos1=50_005)
                let mut seq_far = [b'A'; 30];
                seq_far[4] = b'G'; // pos0 = 50_000 + 4 = 50_004 -> pos1 = 50_005
                write_rec(
                    tid,
                    50_000,
                    b"far_q",
                    0,
                    vec![Cigar::Match(30)],
                    &seq_far,
                    None,
                    None,
                );
            }
        }
        bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
        let counter = BamCounter {
            bam_path: path.to_str().unwrap().into(),
        };

        // Include out-of-order SNP (115 before 105 on chr1) plus multi-cluster gap (>16 KiB)
        let mut regions = Vec::new();
        for c in 1..=4 {
            let chrom = format!("chr{c}");
            let order = if c == 1 {
                [115, 105, 130, 50_005]
            } else {
                [105, 115, 130, 50_005]
            };
            for pos in order {
                regions.push(Region {
                    chrom: chrom.clone(),
                    pos,
                    ref_allele: "A".into(),
                    alt_allele: "G".into(),
                });
            }
        }

        let r1 = counter.count_alleles_impl(&regions, 0, 1).unwrap();
        let r2 = counter.count_alleles_impl(&regions, 0, 2).unwrap();
        let r4 = counter.count_alleles_impl(&regions, 0, 4).unwrap();
        assert_eq!(r1, r2, "1 vs 2 thread mismatch");
        assert_eq!(r1, r4, "1 vs 4 thread mismatch");

        // On chr2 (ordered 105, 115, 130, 50_005):
        // - pos 105: shared_q/RG1 (ALT), shared_q/RG2 (REF), conflict_q (consumed, 0), badmate_q (ignored), del_fallthrough (deleted -> skips) => (1, 1, 0)
        // - pos 115: del_fallthrough (REF) => (1, 0, 0)
        // - pos 130: cert_q (ALT via WI/WA) => (0, 1, 0)
        // - pos 50_005: far_q (ALT) => (0, 1, 0)
        assert_eq!(r1[4], (1, 1, 0));
        assert_eq!(r1[5], (1, 0, 0));
        assert_eq!(r1[6], (0, 1, 0));
        assert_eq!(r1[7], (0, 1, 0));

        // On chr1 (115 BEFORE 105): shared_q/RG1 (REF at 115), shared_q/RG2 (REF at 115),
        // conflict_q (both REF at 115 -> REF!), del_fallthrough (REF at 115) => (4, 0, 0) at 115 and (0, 0, 0) at 105!
        assert_eq!(r1[0], (4, 0, 0));
        assert_eq!(r1[1], (0, 0, 0));
        assert_eq!(r1[2], (0, 1, 0));
        assert_eq!(r1[3], (0, 1, 0));
    }
}
