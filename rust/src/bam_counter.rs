#![forbid(unsafe_code)]
use pyo3::prelude::*;
use pyo3::types::{PyList, PyTuple};
use rayon::prelude::*;
use rust_htslib::{
    bam,
    bam::ext::BamRecordExtensions,
    bam::record::{Aux, Cigar},
    bam::Read as BamRead,
};
use rustc_hash::{FxHashMap, FxHashSet};
use std::path::Path;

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

/// Scoped to one chromosome and, for single-cell counting, one barcode.
/// Untagged reads share the empty read-group namespace.
pub(crate) type FragmentKey = (String, String);

pub(crate) fn fragment_key(record: &bam::Record) -> PyResult<FragmentKey> {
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
    Ok((group.to_owned(), name.to_owned()))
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

        let mut seen_reads: FxHashSet<Vec<u8>> = FxHashSet::default();
        let total_variants: usize = regions.len();
        let mut counts: FxHashMap<usize, (u32, u32, u32)> = FxHashMap::default();
        counts.reserve(total_variants);

        // Track skipped records for logging (prevents silent failures)
        let mut skipped_records: u32 = 0;
        const MAX_SKIP_WARNINGS: u32 = 5;

        // Build position -> variant list, preserving encounter order
        let mut pos_map: FxHashMap<u32, Vec<(usize, Region)>> = FxHashMap::default();
        let mut min_pos: u32 = u32::MAX;
        let mut max_pos: u32 = 0;
        for (idx, region) in regions.iter() {
            pos_map
                .entry(region.pos)
                .or_default()
                .push((*idx, region.clone()));
            if region.pos < min_pos {
                min_pos = region.pos;
            }
            if region.pos > max_pos {
                max_pos = region.pos;
            }
        }

        if pos_map.is_empty() {
            return Ok(counts);
        }

        // Fetch the span covering all SNPs on this chromosome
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

        // For each read, assign to the earliest SNP in encounter order that it overlaps
        let read_iter = bam.records();
        for res in read_iter {
            let record = match res {
                Ok(r) => r,
                Err(e) => {
                    skipped_records += 1;
                    if skipped_records <= MAX_SKIP_WARNINGS {
                        eprintln!("[WARN] Skipped corrupted BAM record on {chrom}: {e}");
                    }
                    continue;
                }
            };
            if record.is_unmapped() {
                continue;
            }
            let qname = record.qname().to_vec();
            if seen_reads.contains(&qname) {
                continue;
            }

            // Native `WI`/`WA` combinatorics tag fast path:
            if matches!(record.aux(b"WI"), Ok(Aux::String(_))) {
                let mut best_cert: Option<(usize, &str)> = None;
                for (enc_idx, region) in regions.iter() {
                    let lid = format!(
                        "{}:{}:{}:{}",
                        chrom, region.pos, region.ref_allele, region.alt_allele
                    );
                    if let Some(call_s) = extract_wi_wa_call(&record, &lid) {
                        if best_cert.is_none_or(|(b_idx, _)| *enc_idx < b_idx) {
                            best_cert = Some((*enc_idx, call_s));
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
                    seen_reads.insert(qname);
                }
                continue;
            }
            if record_ws_is_zero(&record) {
                continue;
            }
            if has_comb_provenance && regions.iter().all(|(_, r)| !r.is_snp()) {
                continue;
            }

            // Find earliest-overlap SNP by encounter index
            let mut best: Option<(usize, &Region, usize, u32)> = None; // (encounter_idx, region, qpos, pos1)
            for pair in record.aligned_pairs() {
                let qpos = pair[0];
                let rpos = pair[1];
                if qpos < 0 || rpos < 0 {
                    continue;
                }
                let pos1 = (rpos as u32).saturating_add(1);
                if let Some(list) = pos_map.get(&pos1) {
                    for (enc_idx, region) in list {
                        if has_comb_provenance && !region.is_snp() {
                            continue;
                        }
                        if let Some((best_idx, _, _, _)) = best {
                            if *enc_idx >= best_idx {
                                continue;
                            }
                        }
                        best = Some((*enc_idx, region, qpos as usize, pos1));
                    }
                }
            }

            if let Some((enc_idx, region, qpos, pos1)) = best {
                let quals = record.qual();
                if min_qual > 0 && (qpos >= quals.len() || quals[qpos] < min_qual) {
                    continue;
                }

                let entry_counts = counts.entry(enc_idx).or_insert((0, 0, 0));
                let read_allele = if region.is_snp() {
                    // Fast path for SNPs: single base comparison
                    match record.seq()[qpos] {
                        b'A' => "A".to_string(),
                        b'C' => "C".to_string(),
                        b'G' => "G".to_string(),
                        b'T' => "T".to_string(),
                        b'N' => "N".to_string(),
                        _ => continue,
                    }
                } else {
                    // INDEL path: extract sequence span from read
                    // For INDELs, we need to determine which allele the read supports
                    // by comparing the read sequence to expected ref/alt alleles
                    let seq = record.seq();
                    let seq_len = seq.len();

                    // Extract enough bases to compare against both alleles
                    let max_allele_len =
                        std::cmp::max(region.ref_allele.len(), region.alt_allele.len());
                    let end_pos = std::cmp::min(qpos + max_allele_len, seq_len);

                    if qpos >= seq_len {
                        continue;
                    }

                    // Build read sequence string from the relevant positions
                    let mut seq_string = String::with_capacity(end_pos - qpos);
                    for i in qpos..end_pos {
                        let base = match seq[i] {
                            b'A' => 'A',
                            b'C' => 'C',
                            b'G' => 'G',
                            b'T' => 'T',
                            _ => 'N',
                        };
                        seq_string.push(base);
                    }
                    seq_string
                };

                // Compare read allele to ref/alt
                if read_allele == region.ref_allele {
                    entry_counts.0 += 1;
                } else if read_allele == region.alt_allele {
                    entry_counts.1 += 1;
                } else if region.is_snp() {
                    // For SNPs, a mismatch to both is "other"
                    entry_counts.2 += 1;
                } else {
                    // For INDELs, check if read starts with either allele
                    // This handles cases where read extends beyond the variant
                    if read_allele.starts_with(&region.ref_allele) {
                        entry_counts.0 += 1;
                    } else if read_allele.starts_with(&region.alt_allele) {
                        entry_counts.1 += 1;
                    } else {
                        entry_counts.2 += 1;
                    }
                }
                seen_reads.insert(qname.clone());

                if let Some(limit) = debug_sites.get(&(chrom.to_string(), pos1)) {
                    if *limit > 0
                        && entry_counts.0 + entry_counts.1 + entry_counts.2 <= *limit as u32
                    {
                        eprintln!(
                            "[DEBUG VARIANT] {}:{} read={} flags(unmap/sec/supp/dup)={}/{}/{}/{} qpos={} read_seq={} -> idx={} ref={} alt={} snp={}",
                            chrom,
                            pos1,
                            String::from_utf8_lossy(&qname),
                            record.is_unmapped(),
                            record.is_secondary(),
                            record.is_supplementary(),
                            record.is_duplicate(),
                            qpos,
                            read_allele,
                            enc_idx,
                            region.ref_allele,
                            region.alt_allele,
                            region.is_snp()
                        );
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
        let mut seen_reads: FxHashSet<FragmentKey> = FxHashSet::default();
        let mut counts = FxHashMap::default();
        for (idx, region) in regions {
            let target = region.pos.checked_sub(1).ok_or_else(|| {
                PyErr::new::<pyo3::exceptions::PyValueError, _>("SNP positions must be one-based")
            })?;
            if let Err(e) = bam.fetch((chrom, i64::from(target), i64::from(region.pos))) {
                eprintln!(
                    "[WARN] Failed to fetch {chrom}:{}: {e}. Skipping remaining SNPs.",
                    region.pos
                );
                break;
            }
            let mut votes: FxHashMap<FragmentKey, FragmentVote> = FxHashMap::default();
            let lid = format!(
                "{chrom}:{}:{}:{}",
                region.pos, region.ref_allele, region.alt_allele
            );
            let debug_limit = debug_sites
                .get(&(chrom.to_string(), region.pos))
                .copied()
                .unwrap_or(0);
            for record in bam.records() {
                let record = record.map_err(|e| {
                    PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to read BAM: {e}"))
                })?;
                if !snv_eligible(&record, false) {
                    continue;
                }
                let key = fragment_key(&record)?;
                if seen_reads.contains(&key) {
                    continue;
                }
                if invalid_mate_identity(&record) {
                    votes.insert(key, FragmentVote::invalid_mate());
                    continue;
                }
                let allele = if record_ws_is_zero(&record) {
                    let Some(call) = extract_wi_wa_call(&record, &lid) else {
                        continue;
                    };
                    Allele::certified(call)
                } else {
                    let Some(base) = get_base_at_position(&record, target, min_qual) else {
                        continue;
                    };
                    if votes.len() < debug_limit && !votes.contains_key(&key) {
                        eprintln!(
                            "[DEBUG VARIANT] {chrom}:{} read={} -> idx={idx} base={base}",
                            region.pos,
                            String::from_utf8_lossy(record.qname())
                        );
                    }
                    Allele::classify(&[base as u8], &region.ref_allele, &region.alt_allele)
                };
                votes
                    .entry(key)
                    .and_modify(|vote| vote.observe(allele))
                    .or_insert_with(|| FragmentVote::new(allele));
            }

            let mut site_counts = (0u32, 0u32, 0u32);
            for (name, vote) in votes {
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

/// Get base at genomic position, accounting for CIGAR operations
/// Matches WASP2 behavior: NO quality filtering by default
fn get_base_at_position(
    record: &bam::Record,
    target_pos: u32, // 0-based genomic position
    min_qual: u8,
) -> Option<char> {
    // Get read sequence and qualities
    let seq = record.seq();
    let qual = record.qual();

    // Use aligned_pairs to get CIGAR-aware position mapping
    let aligned_pairs = record.aligned_pairs();

    // Find the query position that aligns to our target reference position
    for pair in aligned_pairs {
        let qpos = pair[0];
        let rpos = pair[1];

        // Check if this is a valid match (not a deletion/insertion)
        if qpos >= 0 && rpos >= 0 && rpos == target_pos as i64 {
            // Optional quality filtering (min_qual=0 means no filtering like WASP2)
            if qpos as usize >= seq.len()
                || (min_qual > 0 && (qual[qpos as usize] == 255 || qual[qpos as usize] < min_qual))
            {
                return None;
            }

            // Get the base (using array indexing)
            let base = char::from(seq[qpos as usize]);
            return Some(base);
        }
    }

    None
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
    let valid_set: FxHashSet<String> = valid_target_lids.into_iter().collect();
    let bam_s = bam_path.to_string();

    py.detach(|| -> PyResult<_> {
        let mut reader = bam::Reader::from_path(&bam_s).map_err(|e| {
            PyErr::new::<pyo3::exceptions::PyIOError, _>(format!("Failed to open BAM {bam_s}: {e}"))
        })?;
        let bgzf_t = threads.clamp(1, 4);
        if bgzf_t > 1 {
            let _ = reader.set_threads(bgzf_t);
        }

        // Map `(tid, pos1)` -> `(locus_id, ref_byte, alt_byte)` for O(1) CIGAR run lookups:
        let mut snvs_by_tid: FxHashMap<i32, FxHashMap<u32, (String, u8, u8)>> =
            FxHashMap::default();
        if is_joint && !pure_snvs.is_empty() {
            let hdr = reader.header().clone();
            for (ch, pos1, lid, ref_s, alt_s) in pure_snvs {
                if let Some(tid_u32) = hdr.tid(ch.as_bytes()) {
                    if let (Some(&rb), Some(&ab)) =
                        (ref_s.as_bytes().first(), alt_s.as_bytes().first())
                    {
                        snvs_by_tid.entry(tid_u32 as i32).or_default().insert(
                            pos1,
                            (lid, rb.to_ascii_uppercase(), ab.to_ascii_uppercase()),
                        );
                    }
                }
            }
        }

        let mut certified: FxHashMap<(String, String), (bool, bool)> = FxHashMap::default(); // (is_alt, is_1a)
        let mut pure_snv_calls: FxHashMap<(String, String), bool> = FxHashMap::default(); // is_alt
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

            if let (Ok(Aux::String(wi_s)), Ok(Aux::String(wa_s))) =
                (record.aux(b"WI"), record.aux(b"WA"))
            {
                if let Ok(Aux::String(wc_s)) = record.aux(b"WC") {
                    for ((lid, call_s), c1a_s) in
                        wi_s.split(',').zip(wa_s.split(',')).zip(wc_s.split(','))
                    {
                        if (call_s == "REF" || call_s == "ALT") && valid_set.contains(lid) {
                            let is_alt = call_s == "ALT";
                            let is_1a = c1a_s == "1";
                            let key = (lid.to_string(), qn_str.to_string());
                            certified
                                .entry(key)
                                .and_modify(|e| e.1 = e.1 || is_1a)
                                .or_insert((is_alt, is_1a));
                        }
                    }
                } else {
                    for (lid, call_s) in wi_s.split(',').zip(wa_s.split(',')) {
                        if (call_s == "REF" || call_s == "ALT") && valid_set.contains(lid) {
                            let is_alt = call_s == "ALT";
                            let key = (lid.to_string(), qn_str.to_string());
                            certified.entry(key).or_insert((is_alt, false));
                        }
                    }
                }
            }

            if is_joint && !record_ws_is_zero(&record) && record.tid() >= 0 && record.seq_len() > 0
            {
                if let Some(tid_map) = snvs_by_tid.get(&record.tid()) {
                    let seq = record.seq();
                    let mut qpos: usize = 0;
                    let mut rpos0: u32 = record.pos().max(0) as u32;
                    for op in record.cigar().iter() {
                        match *op {
                            Cigar::Match(len) | Cigar::Equal(len) | Cigar::Diff(len) => {
                                for step in 0..len {
                                    let pos1 = rpos0 + step + 1;
                                    if let Some((lid, rb, ab)) = tid_map.get(&pos1) {
                                        let key = (lid.clone(), qn_str.to_string());
                                        if let std::collections::hash_map::Entry::Vacant(slot) =
                                            pure_snv_calls.entry(key)
                                        {
                                            let base =
                                                seq[qpos + step as usize].to_ascii_uppercase();
                                            if base == *rb {
                                                slot.insert(false);
                                            } else if base == *ab {
                                                slot.insert(true);
                                            }
                                        }
                                    }
                                }
                                qpos += len as usize;
                                rpos0 += len;
                            }
                            Cigar::Ins(len) | Cigar::SoftClip(len) => {
                                qpos += len as usize;
                            }
                            Cigar::Del(len) | Cigar::RefSkip(len) => {
                                rpos0 += len;
                            }
                            Cigar::HardClip(_) | Cigar::Pad(_) => {}
                        }
                    }
                }
            }
        }

        let mut cert_out: Vec<(String, String, String, bool)> = certified
            .into_iter()
            .map(|((lid, qn), (is_alt, is_1a))| {
                (
                    lid,
                    qn,
                    if is_alt {
                        "ALT".to_string()
                    } else {
                        "REF".to_string()
                    },
                    is_1a,
                )
            })
            .collect();
        cert_out.sort_unstable();

        let mut snv_out: Vec<(String, String, String)> = pure_snv_calls
            .into_iter()
            .map(|((lid, qn), is_alt)| {
                (
                    lid,
                    qn,
                    if is_alt {
                        "ALT".to_string()
                    } else {
                        "REF".to_string()
                    },
                )
            })
            .collect();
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
}
