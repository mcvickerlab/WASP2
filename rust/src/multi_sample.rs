//! Multi-sample support for BAM remapping
//!
//! Extends the single-sample Rust implementation to handle multiple samples.
//! This enables the full Rust acceleration path for multi-sample WASP2 runs.
//!
//! # Key Differences from Single-Sample
//!
//! Build phase assignments within each donor and deduplicate across donors.
//!
//! For example, with 2 samples at 1 variant:
//! - Sample1: A|G
//! - Sample2: A|T
//! - Unique combinations: [A], [G], [T] = 3 sequences (not 4, since A appears twice)
//!
//! # Data Flow
//! 1. VCF → BED with multi-sample genotypes
//! 2. BAM-BED intersection outputs all sample GTs per read-variant overlap
//! 3. parse_intersect_bed_multi() parses multi-sample genotypes
//! 4. fragment_haplotypes() finds unique allele sets
//! 5. Each unique combination generates one output sequence
//!
//! # INDEL Support (v1.2+)
//!
//! Uses CIGAR-aware position mapping via `cigar_utils::build_ref2query_maps()`.
//! This properly handles reads with insertions/deletions in their alignment.

use anyhow::{Context, Result};
use rustc_hash::FxHashMap;
use std::collections::BTreeSet;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use crate::cigar_utils;
use crate::snv_phase::{Call, PhaseGroup};

// ============================================================================
// Data Structures
// ============================================================================

/// Variant span for multi-sample processing
///
/// Unlike single-sample VariantSpan which stores just (hap1, hap2),
/// this stores alleles for ALL samples at this variant position.
#[derive(Debug, Clone)]
pub struct VariantSpanMulti {
    /// Chromosome name
    pub chrom: String,
    /// Read start position (from BAM)
    pub start: u32,
    /// Read stop position (from BAM)
    pub stop: u32,
    /// Variant start position (from VCF/BED)
    pub vcf_start: u32,
    /// Variant stop position (from VCF/BED)
    pub vcf_stop: u32,
    /// Mate number (1 or 2)
    pub mate: u8,
    /// Reference allele
    pub ref_allele: String,
    /// Alternate allele
    pub alt_allele: String,
    /// Per-sample alleles: [(hap1_s1, hap2_s1), (hap1_s2, hap2_s2), ...]
    pub sample_alleles: Vec<(String, String)>,
    /// PS is scoped to a donor and chromosome. Missing PS is the implicit phased block.
    pub phase_sets: Vec<Option<u32>>,
}

/// Multi-sample variant store for intersection output
pub type MultiSampleVariants = FxHashMap<Vec<u8>, Vec<VariantSpanMulti>>;

// ============================================================================
// BED Parsing
// ============================================================================

#[derive(Debug)]
pub(crate) struct ConflictingGenotypes {
    chrom: String,
    position: u64,
}

impl std::fmt::Display for ConflictingGenotypes {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Conflicting genotypes for duplicate variant at {}:{}",
            self.chrom, self.position
        )
    }
}

impl std::error::Error for ConflictingGenotypes {}

/// Parse multi-sample intersection BED file
///
/// Expected format (12 + N columns for N samples):
/// ```text
/// chrom  start  end  read/mate  mapq  strand  vcf_chrom  vcf_start  vcf_end  ref  alt  GT_S1  GT_S2  ...
/// chr10  100    200  readA/1    60    +       chr10      150        151      A    G    A|G    A|A    ...
/// ```
///
/// # Arguments
/// * `intersect_bed` - Path to bedtools intersect output
/// * `num_samples` - Number of samples (determines column count)
///
/// # Returns
/// HashMap mapping read names to their variant spans with all sample genotypes
pub fn parse_intersect_bed_multi<P: AsRef<Path>>(
    intersect_bed: P,
    num_samples: usize,
) -> Result<MultiSampleVariants> {
    let file =
        File::open(intersect_bed.as_ref()).context("Failed to open intersection BED file")?;
    let mut reader = BufReader::with_capacity(1024 * 1024, file);

    let mut variants: MultiSampleVariants = FxHashMap::default();
    let expected_cols = 11 + num_samples;
    let mut line = String::with_capacity(256 + num_samples * 6);

    let mut line_count = 0;
    let mut skipped_count = 0;

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.strip_suffix('\n').unwrap_or(&line);
        let trimmed = trimmed.strip_suffix('\r').unwrap_or(trimmed);
        line_count += 1;

        // Expected columns: 11 base columns + num_samples genotype columns
        if trimmed.bytes().filter(|&b| b == b'\t').count() + 1 < expected_cols {
            skipped_count += 1;
            line.clear();
            continue;
        }

        let mut fields = trimmed.split('\t');
        let chrom_str = fields.next().unwrap_or("");
        let start = fields
            .next()
            .unwrap_or("")
            .parse::<u32>()
            .context("Failed to parse read start")?;
        let stop = fields
            .next()
            .unwrap_or("")
            .parse::<u32>()
            .context("Failed to parse read stop")?;
        let read_with_mate = fields.next().unwrap_or("");
        let _mapq = fields.next();
        let _strand = fields.next();
        let _vcf_chrom = fields.next();
        let vcf_start = fields
            .next()
            .unwrap_or("")
            .parse::<u32>()
            .context("Failed to parse vcf_start")?;
        let vcf_stop = fields
            .next()
            .unwrap_or("")
            .parse::<u32>()
            .context("Failed to parse vcf_stop")?;
        let ref_allele = fields.next().unwrap_or("").to_ascii_uppercase();
        let alt_allele = fields.next().unwrap_or("").to_ascii_uppercase();

        // Parse read name and mate (must contain exactly one '/')
        let Some((read_name_str, mate_str)) = read_with_mate.split_once('/') else {
            skipped_count += 1;
            line.clear();
            continue;
        };
        if mate_str.contains('/') {
            skipped_count += 1;
            line.clear();
            continue;
        }
        let read_name_bytes = read_name_str.as_bytes();
        let mate = mate_str
            .parse::<u8>()
            .context("Failed to parse mate number")?;

        // Resolve indices using this variant's alleles before sequence generation.
        let mut sample_alleles = Vec::with_capacity(num_samples);
        let mut phase_sets = Vec::with_capacity(num_samples);
        for gt in fields.take(num_samples) {
            if gt.contains('.') {
                sample_alleles.push((".".to_string(), ".".to_string()));
                phase_sets.push(None);
                continue;
            }
            let call = Call::parse(vcf_start, gt, &ref_allele, &alt_allele)
                .with_context(|| format!("Invalid genotype at {chrom_str}:{}", vcf_start + 1))?;
            let ps = match call.group {
                PhaseGroup::Block(ps) => ps,
                PhaseGroup::Site(_) if call.first == call.second => None,
                PhaseGroup::Site(_) => {
                    anyhow::bail!("Unphased heterozygote at {chrom_str}:{}", vcf_start + 1)
                }
            };
            sample_alleles.push((
                call.first.to_ascii_uppercase(),
                call.second.to_ascii_uppercase(),
            ));
            phase_sets.push(ps);
        }

        // One alignment can overlap multiple variants. Suppress only repeated
        // intersections for the same mate, alignment and variant.
        if let Some(spans) = variants.get_mut(read_name_bytes) {
            if let Some(previous) = spans.iter().find(|s| {
                s.vcf_start == vcf_start
                    && s.vcf_stop == vcf_stop
                    && s.mate == mate
                    && s.start == start
                    && s.stop == stop
                    && s.chrom == chrom_str
                    && s.ref_allele == ref_allele
                    && s.alt_allele == alt_allele
            }) {
                if previous.sample_alleles != sample_alleles || previous.phase_sets != phase_sets {
                    anyhow::bail!(ConflictingGenotypes {
                        chrom: chrom_str.to_string(),
                        position: u64::from(vcf_start) + 1,
                    });
                }
                line.clear();
                continue;
            }
            spans.push(VariantSpanMulti {
                chrom: chrom_str.to_string(),
                start,
                stop,
                vcf_start,
                vcf_stop,
                mate,
                ref_allele,
                alt_allele,
                sample_alleles,
                phase_sets,
            });
        } else {
            variants.insert(
                read_name_bytes.to_vec(),
                vec![VariantSpanMulti {
                    chrom: chrom_str.to_string(),
                    start,
                    stop,
                    vcf_start,
                    vcf_stop,
                    mate,
                    ref_allele,
                    alt_allele,
                    sample_alleles,
                    phase_sets,
                }],
            );
        }
        line.clear();
    }

    eprintln!(
        "  Parsed {} lines, {} unique read-variant pairs, {} skipped",
        line_count,
        variants.len(),
        skipped_count
    );

    Ok(variants)
}

// ============================================================================
// Fragment haplotypes
// ============================================================================

/// Zero-copy borrowed haplotype signature builder used in hot remapping loops.
/// Uses `SmallVec<[&str; 8]>` and reuses per-donor scratch buffers so repeated
/// donor haplotypes incur zero String clones or heap allocations.
fn fragment_haplotypes_borrowed<'a>(
    variants: &[&'a VariantSpanMulti],
    limit: usize,
) -> BTreeSet<smallvec::SmallVec<[&'a str; 8]>> {
    let mut unique: BTreeSet<smallvec::SmallVec<[&'a str; 8]>> = BTreeSet::new();
    let Some(first) = variants.first() else {
        return unique;
    };
    let mut blocks: FxHashMap<(&'a str, Option<u32>), (usize, bool)> = FxHashMap::default();
    let mut sites: smallvec::SmallVec<[(&'a str, &'a str, Option<(usize, bool)>); 8]> =
        smallvec::SmallVec::with_capacity(variants.len());

    'donor: for sample in 0..first.sample_alleles.len() {
        blocks.clear();
        sites.clear();
        for v in variants {
            let (a, b) = &v.sample_alleles[sample];
            let a = a.as_str();
            let b = b.as_str();
            if a == "." || b == "." {
                continue 'donor;
            }
            let axis = if a == b {
                None
            } else {
                let next = blocks.len();
                let key = (v.chrom.as_str(), v.phase_sets[sample]);
                Some(*blocks.entry(key).or_insert((next, a > b)))
            };
            sites.push((a, b, axis));
        }
        let width = blocks.len();
        let count = 1usize.checked_shl(width as u32).unwrap_or(usize::MAX);
        for rank in 0..count.min(limit) {
            let mut signature: smallvec::SmallVec<[&'a str; 8]> =
                smallvec::SmallVec::with_capacity(sites.len());
            for &(a, b, axis) in &sites {
                let second = axis.is_some_and(|(index, reverse)| {
                    let bit = rank.checked_shr((width - index - 1) as u32).unwrap_or(0);
                    reverse ^ (bit & 1 != 0)
                });
                signature.push(if second { b } else { a });
            }
            unique.insert(signature);
            if unique.len() > limit {
                unique.pop_last();
            }
        }
    }
    unique
}

/// Visit phase blocks in order of their first heterozygote. Put the smaller
/// allele first there, so binary assignment order is lexicographic even for
/// interleaved blocks. A donor's first K signatures suffice for the global
/// first K. This bounds work even when every site belongs to a separate block.
fn fragment_haplotypes(variants: &[&VariantSpanMulti], limit: usize) -> BTreeSet<Vec<String>> {
    fragment_haplotypes_borrowed(variants, limit)
        .into_iter()
        .map(|sig| sig.into_iter().map(str::to_owned).collect())
        .collect()
}

// The legacy helpers have no sequence budget. Do not expand a multi-block
// fragment through an interface that cannot bound combinatorial growth.
fn legacy_haplotypes(variants: &[&VariantSpanMulti]) -> Result<BTreeSet<Vec<String>>> {
    let limit = variants.first().map_or(0, |v| v.sample_alleles.len() * 2);
    let signatures = fragment_haplotypes(variants, limit + 1);
    anyhow::ensure!(
        signatures.len() <= limit,
        "Multiple phase blocks require a sequence budget"
    );
    Ok(signatures)
}

// ============================================================================
// Sequence Generation (CIGAR-Aware)
// ============================================================================

/// Apply allele substitutions using CIGAR-aware position mapping
///
/// This is the CORRECT implementation that handles reads with insertions/deletions
/// in their CIGAR string. The naive `offset = ref_pos - read_start` approach fails
/// when the read's alignment includes indels.
///
/// # Arguments
/// * `seq` - Original read sequence
/// * `qual` - Original quality scores
/// * `variants` - Variant spans overlapping this read
/// * `alleles` - Alleles to substitute (one per variant)
/// * `ref2query_left` - Left position mapping from cigar_utils
/// * `ref2query_right` - Right position mapping from cigar_utils
///
/// # Returns
/// (new_sequence, new_quality) with substitutions applied
pub fn apply_allele_substitutions_cigar_aware(
    seq: &[u8],
    qual: &[u8],
    variants: &[&VariantSpanMulti],
    alleles: &[String],
    ref2query_left: &FxHashMap<i64, usize>,
    ref2query_right: &FxHashMap<i64, usize>,
) -> Result<(Vec<u8>, Vec<u8>)> {
    if variants.is_empty() {
        return Ok((seq.to_vec(), qual.to_vec()));
    }

    // Convert variants to position tuples for direct zero-allocation slicing
    let mut variant_positions: smallvec::SmallVec<[(usize, usize); 8]> =
        smallvec::SmallVec::with_capacity(variants.len());

    for variant in variants.iter() {
        let ref_start = variant.vcf_start as i64;
        let ref_end = variant.vcf_stop as i64;

        // Get query positions using CIGAR-aware mapping
        let query_start = ref2query_left.get(&ref_start).copied().ok_or_else(|| {
            anyhow::anyhow!(
                "Variant at ref {ref_start} not in left map (read may not cover variant)"
            )
        })?;

        // For end: use right mapping for ref_end - 1, then add 1
        let query_end = ref2query_right
            .get(&(ref_end - 1))
            .map(|&p| p + 1)
            .ok_or_else(|| anyhow::anyhow!("Variant at ref {} not in right map", ref_end - 1))?;

        validate_variant_query_interval(
            variant,
            query_start,
            query_end,
            variant_positions.last().map_or(0, |&(_, end)| end),
            seq.len(),
            qual.len(),
        )?;
        variant_positions.push((query_start, query_end));
    }

    let allele_refs: smallvec::SmallVec<[&str; 8]> = alleles.iter().map(String::as_str).collect();
    Ok(apply_resolved_substitutions(
        seq,
        qual,
        &variant_positions,
        &allele_refs,
    ))
}

#[inline]
fn validate_variant_query_interval(
    variant: &VariantSpanMulti,
    query_start: usize,
    query_end: usize,
    previous_end: usize,
    seq_len: usize,
    qual_len: usize,
) -> Result<()> {
    let ref_start = variant.vcf_start as i64;
    anyhow::ensure!(
        previous_end <= query_start
            && query_start < query_end
            && query_end <= seq_len
            && query_end <= qual_len,
        "Invalid or overlapping query interval at reference position {ref_start}"
    );
    if variant.ref_allele.len() == 1 && variant.alt_allele.split(',').all(|alt| alt.len() == 1) {
        anyhow::ensure!(
            query_end - query_start == 1,
            "SNV at reference position {ref_start} does not map to a single base"
        );
    }
    Ok(())
}

/// Resolve and validate all variant `(query_start, query_end)` intervals for a read ONCE
/// directly from `read.raw_cigar()`, avoiding per-haplotype HashMap construction.
fn resolve_variant_positions_for_read(
    read: &rust_htslib::bam::Record,
    seq_len: usize,
    qual_len: usize,
    variants: &[&VariantSpanMulti],
) -> Result<smallvec::SmallVec<[(usize, usize); 8]>> {
    let mut positions: smallvec::SmallVec<[(usize, usize); 8]> =
        smallvec::SmallVec::with_capacity(variants.len());
    if variants.is_empty() {
        return Ok(positions);
    }
    let mut intervals: smallvec::SmallVec<[(i64, i64); 8]> =
        smallvec::SmallVec::with_capacity(variants.len());
    for v in variants {
        intervals.push((v.vcf_start as i64, v.vcf_stop as i64));
    }
    let mut resolved: smallvec::SmallVec<[(Option<usize>, Option<usize>); 8]> =
        smallvec::SmallVec::new();
    cigar_utils::resolve_ref_intervals_left_right(read, &intervals, &mut resolved);

    for (variant, &(left, right)) in variants.iter().zip(resolved.iter()) {
        let ref_start = variant.vcf_start as i64;
        let ref_end = variant.vcf_stop as i64;
        let query_start = left.ok_or_else(|| {
            anyhow::anyhow!(
                "Variant at ref {ref_start} not in left map (read may not cover variant)"
            )
        })?;
        let query_end = right
            .map(|p| p + 1)
            .ok_or_else(|| anyhow::anyhow!("Variant at ref {} not in right map", ref_end - 1))?;
        let previous_end = positions.last().map_or(0, |&(_, end)| end);
        validate_variant_query_interval(
            variant,
            query_start,
            query_end,
            previous_end,
            seq_len,
            qual_len,
        )?;
        positions.push((query_start, query_end));
    }
    Ok(positions)
}

/// Apply allele substitutions directly from pre-validated `(query_start, query_end)` slices
/// without intermediate `segment_sequence` vector allocations.
#[inline]
fn apply_resolved_substitutions(
    seq: &[u8],
    qual: &[u8],
    variant_positions: &[(usize, usize)],
    alleles: &[&str],
) -> (Vec<u8>, Vec<u8>) {
    if variant_positions.is_empty() {
        return (seq.to_vec(), qual.to_vec());
    }
    let mut new_seq = Vec::with_capacity(seq.len());
    let mut new_qual = Vec::with_capacity(qual.len());
    let mut last_end = 0usize;

    for (variant_idx, &(query_start, query_end)) in variant_positions.iter().enumerate() {
        new_seq.extend_from_slice(&seq[last_end..query_start]);
        new_qual.extend_from_slice(&qual[last_end..query_start]);

        if variant_idx < alleles.len() {
            let allele_bytes = alleles[variant_idx].as_bytes();
            new_seq.extend_from_slice(allele_bytes);

            let orig_len = query_end - query_start;
            let allele_len = allele_bytes.len();
            let qual_seg = &qual[query_start..query_end];
            if allele_len == orig_len {
                new_qual.extend_from_slice(qual_seg);
            } else if allele_len < orig_len {
                new_qual.extend_from_slice(&qual_seg[..allele_len.min(qual_seg.len())]);
            } else {
                new_qual.extend_from_slice(qual_seg);
                let extra_needed = allele_len.saturating_sub(orig_len);
                new_qual.extend(std::iter::repeat_n(30u8, extra_needed));
            }
        }
        last_end = query_end;
    }

    new_seq.extend_from_slice(&seq[last_end..]);
    new_qual.extend_from_slice(&qual[last_end..]);
    (new_seq, new_qual)
}

/// Legacy function for backwards compatibility (DEPRECATED)
///
/// WARNING: This function uses naive offset calculation that fails for reads
/// with insertions/deletions in their CIGAR string. Use
/// `apply_allele_substitutions_cigar_aware` or `generate_multi_sample_sequences_from_record`
/// instead.
#[deprecated(
    since = "1.2.0",
    note = "Use apply_allele_substitutions_cigar_aware instead"
)]
#[allow(dead_code)]
pub fn apply_allele_substitutions(
    seq: &[u8],
    qual: &[u8],
    variants: &[&VariantSpanMulti],
    alleles: &[String],
    read_start: u32,
) -> Result<(Vec<u8>, Vec<u8>)> {
    let mut new_seq = seq.to_vec();
    let mut new_qual = qual.to_vec();

    // Apply each substitution (naive offset - ONLY works for simple CIGAR like 150M)
    for (variant, allele) in variants.iter().zip(alleles.iter()) {
        let var_pos = variant.vcf_start;

        if var_pos >= read_start {
            let offset = (var_pos - read_start) as usize;

            if offset < new_seq.len() {
                let ref_len = variant.ref_allele.len();
                let alt_len = allele.len();

                if ref_len == 1 && alt_len == 1 {
                    new_seq[offset] = allele.as_bytes()[0];
                } else if ref_len > alt_len {
                    if offset + ref_len <= new_seq.len() {
                        for (i, b) in allele.bytes().enumerate() {
                            if offset + i < new_seq.len() {
                                new_seq[offset + i] = b;
                            }
                        }
                        let remove_start = offset + alt_len;
                        let remove_end = offset + ref_len;
                        if remove_end <= new_seq.len() {
                            new_seq.drain(remove_start..remove_end);
                            new_qual.drain(remove_start..remove_end);
                        }
                    }
                } else if alt_len > ref_len && offset + ref_len <= new_seq.len() {
                    for (i, b) in allele.bytes().take(ref_len).enumerate() {
                        new_seq[offset + i] = b;
                    }
                    let insert_pos = offset + ref_len;
                    let extra_bases: Vec<u8> = allele.bytes().skip(ref_len).collect();
                    let extra_qual: Vec<u8> = vec![30; extra_bases.len()];

                    for (i, (b, q)) in extra_bases.iter().zip(extra_qual.iter()).enumerate() {
                        new_seq.insert(insert_pos + i, *b);
                        new_qual.insert(insert_pos + i, *q);
                    }
                }
            }
        }
    }

    Ok((new_seq, new_qual))
}

/// Generate haplotype sequences from a BAM record with CIGAR awareness
///
/// This is the CORRECT entry point for multi-sample sequence generation.
/// It uses the BAM record's CIGAR string to properly map variant positions.
///
/// # Arguments
/// * `read` - BAM record with CIGAR information
/// * `variants` - Variant spans overlapping this read
///
/// # Returns
/// Vector of (sequence, quality) pairs, one per unique haplotype
#[allow(dead_code)] // Retained for callers that generate haplotypes for one record.
pub fn generate_multi_sample_sequences_from_record(
    read: &rust_htslib::bam::Record,
    variants: &[&VariantSpanMulti],
) -> Result<Vec<(Vec<u8>, Vec<u8>)>> {
    if variants.is_empty() {
        let seq = read.seq().as_bytes();
        let qual = read.qual().to_vec();
        return Ok(vec![(seq, qual)]);
    }

    // Build CIGAR-aware position maps
    let (ref2query_left, ref2query_right) = cigar_utils::build_ref2query_maps(read);

    let seq = read.seq().as_bytes();
    let qual = read.qual().to_vec();

    // Generate unique allele combinations
    let combinations = legacy_haplotypes(variants)?;

    let mut results = Vec::with_capacity(combinations.len());

    for alleles in combinations {
        match apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            variants,
            &alleles,
            &ref2query_left,
            &ref2query_right,
        ) {
            Ok((new_seq, new_qual)) => results.push((new_seq, new_qual)),
            Err(e) => {
                // Log error but continue - variant may not overlap read properly
                eprintln!("Warning: failed to apply substitution: {e}");
                continue;
            }
        }
    }

    // If all combinations failed, return original
    if results.is_empty() {
        results.push((seq, qual));
    }

    Ok(results)
}

/// Legacy function - DEPRECATED
///
/// Use `generate_multi_sample_sequences_from_record` instead.
#[deprecated(
    since = "1.2.0",
    note = "Use generate_multi_sample_sequences_from_record instead"
)]
#[allow(dead_code)]
pub fn generate_multi_sample_sequences(
    seq: &[u8],
    qual: &[u8],
    variants: &[&VariantSpanMulti],
    read_start: u32,
) -> Result<Vec<(Vec<u8>, Vec<u8>)>> {
    let combinations = legacy_haplotypes(variants)?;

    let mut results = Vec::with_capacity(combinations.len());

    #[allow(deprecated)]
    for alleles in combinations {
        let (new_seq, new_qual) =
            apply_allele_substitutions(seq, qual, variants, &alleles, read_start)?;
        results.push((new_seq, new_qual));
    }

    Ok(results)
}

// ============================================================================
// Full Multi-Sample Remapping Pipeline
// ============================================================================

use rust_htslib::{bam, bam::Read as BamRead};
use std::io::{BufWriter, Write};

/// Statistics for multi-sample remapping
#[derive(Debug, Default, Clone)]
pub struct MultiSampleRemapStats {
    pub pairs_processed: usize,
    pub pairs_with_variants: usize,
    pub haplotypes_generated: usize,
    pub reads_discarded: usize,
}

/// Remap reads for a chromosome with multi-sample support
///
/// This is the multi-sample equivalent of `swap_alleles_for_chrom` in bam_remapper.rs.
/// Uses the unique haplotype column logic to match Python's `swap_chrom_alleles_multi`.
///
/// # Arguments
/// * `bam_path` - Path to BAM file
/// * `variants` - Multi-sample variants from `parse_intersect_bed_multi`
/// * `chrom` - Chromosome to process
/// * `out_r1` - Output FASTQ path for R1
/// * `out_r2` - Output FASTQ path for R2
/// * `max_seqs` - Maximum sequences to generate per read pair
///
/// # Returns
/// (pairs_processed, haplotypes_generated)
pub fn swap_alleles_for_chrom_multi(
    bam_path: &str,
    variants: &MultiSampleVariants,
    chrom: &str,
    out_r1: &str,
    out_r2: &str,
    max_seqs: usize,
) -> Result<MultiSampleRemapStats> {
    use rustc_hash::FxHashMap;

    let mut bam = bam::IndexedReader::from_path(bam_path).context("Failed to open BAM file")?;

    // Enable parallel BGZF decompression (2 threads per chromosome worker)
    bam.set_threads(2).ok();

    let mut stats = MultiSampleRemapStats::default();

    // Get chromosome tid
    let header = bam.header().clone();
    let tid = match header.tid(chrom.as_bytes()) {
        Some(t) => t,
        None => {
            eprintln!("  Chromosome {chrom} not found in BAM, skipping");
            return Ok(stats);
        }
    };

    bam.fetch(tid as i32)
        .context("Failed to fetch chromosome")?;

    // Open output files
    let r1_file = std::fs::File::create(out_r1).context("Failed to create R1 output file")?;
    let r2_file = std::fs::File::create(out_r2).context("Failed to create R2 output file")?;
    let mut r1_writer = BufWriter::with_capacity(1024 * 1024, r1_file);
    let mut r2_writer = BufWriter::with_capacity(1024 * 1024, r2_file);

    // Pair reads with strict mate-flag and duplicate-primary validation
    use rustc_hash::FxHashSet;
    let mut read_dict: FxHashMap<Vec<u8>, bam::Record> = FxHashMap::default();
    let mut corrupt_qnames: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut completed_qnames: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut free_records: Vec<bam::Record> = Vec::new();
    let mut read = bam::Record::new();

    while let Some(result) = bam.read(&mut read) {
        result.context("Failed to read BAM record")?;

        if read.is_secondary() || read.is_supplementary() {
            stats.reads_discarded += 1;
            continue;
        }

        // Filter: mapped proper pairs with complementary mate bit set
        if read.is_unmapped()
            || !read.is_paired()
            || !read.is_proper_pair()
            || (read.is_first_in_template() == read.is_last_in_template())
        {
            stats.reads_discarded += 1;
            continue;
        }

        let qname_slice = read.qname();
        if corrupt_qnames.contains(qname_slice) || completed_qnames.contains(qname_slice) {
            corrupt_qnames.insert(qname_slice.to_vec());
            stats.reads_discarded += 1;
            continue;
        }

        if let Some((read_name, mate)) = read_dict.remove_entry(qname_slice) {
            if read.is_first_in_template() == mate.is_first_in_template() {
                corrupt_qnames.insert(read_name);
                free_records.push(mate);
                stats.reads_discarded += 2;
                continue;
            }
            completed_qnames.insert(read_name);
            stats.pairs_processed += 1;

            // Determine R1 and R2
            let (read1, read2) = if read.is_first_in_template() {
                (&read, &mate)
            } else {
                (&mate, &read)
            };

            // Process this pair
            process_read_pair_multi(
                read1,
                read2,
                variants,
                &mut r1_writer,
                &mut r2_writer,
                &mut stats,
                max_seqs,
            )?;
            free_records.push(mate);
        } else {
            let read_name = qname_slice.to_vec();
            let next_rec = free_records.pop().unwrap_or_default();
            let stored = std::mem::replace(&mut read, next_rec);
            read_dict.insert(read_name, stored);
        }
    }

    stats.reads_discarded += read_dict.len();

    r1_writer.flush()?;
    r2_writer.flush()?;

    Ok(stats)
}

/// Process a read pair for multi-sample remapping (CIGAR-aware)
///
/// Selects shared haplotype columns across mates and applies CIGAR-aware edits.
fn process_read_pair_multi<W: Write>(
    read1: &bam::Record,
    read2: &bam::Record,
    variants: &MultiSampleVariants,
    r1_writer: &mut BufWriter<W>,
    r2_writer: &mut BufWriter<W>,
    stats: &mut MultiSampleRemapStats,
    max_seqs: usize,
) -> Result<()> {
    let read_name = read1.qname();

    // Look up variants for this read
    let read_variants = match variants.get(read_name) {
        Some(v) => v,
        None => return Ok(()), // No variants for this read
    };

    stats.pairs_with_variants += 1;

    // Select columns jointly across both mates, preserving donor/haplotype
    // correspondence even when one mate has fewer unique allele patterns.
    let mut all_variants: smallvec::SmallVec<[&VariantSpanMulti; 8]> =
        read_variants.iter().collect();
    // Sort the signature as well as the substitutions. Either mate may
    // have been encountered first in the alignment stream.
    all_variants.sort_unstable_by_key(|v| (v.mate, v.vcf_start, v.vcf_stop));
    let split = all_variants.partition_point(|v| v.mate == 1);
    let (r1_variants, r2_variants) = all_variants.split_at(split);

    // At most one signature can reproduce the original pair.
    let haplotypes = fragment_haplotypes_borrowed(&all_variants, max_seqs.saturating_add(1));
    if haplotypes.is_empty() {
        return Ok(());
    }

    // Decode sequences and resolve CIGAR query intervals ONCE per mate (outside haplotype loop).
    let mut r1_seq = Vec::with_capacity(read1.seq_len());
    let mut r2_seq = Vec::with_capacity(read2.seq_len());
    crate::seq_decode::decode_seq_into(read1, &mut r1_seq);
    crate::seq_decode::decode_seq_into(read2, &mut r2_seq);
    let r1_qual = read1.qual();
    let r2_qual = read2.qual();

    let (r1_positions, r2_positions) = match (
        resolve_variant_positions_for_read(read1, r1_seq.len(), r1_qual.len(), r1_variants),
        resolve_variant_positions_for_read(read2, r2_seq.len(), r2_qual.len(), r2_variants),
    ) {
        (Ok(first), Ok(second)) => (first, second),
        // As in the archived remapper, a gap at a required variant
        // invalidates the pair rather than silently dropping a haplotype.
        _ => return Ok(()),
    };

    let mut pairs_to_write = Vec::with_capacity(haplotypes.len().min(max_seqs));
    for alleles in haplotypes {
        if pairs_to_write.len() == max_seqs {
            break;
        }
        let (one, two) = alleles.split_at(split);
        let (r1_hap_seq, r1_hap_qual) =
            apply_resolved_substitutions(&r1_seq, r1_qual, &r1_positions, one);
        let (r2_hap_seq, r2_hap_qual) =
            apply_resolved_substitutions(&r2_seq, r2_qual, &r2_positions, two);
        if r1_hap_seq != r1_seq || r2_hap_seq != r2_seq {
            pairs_to_write.push((r1_hap_seq, r1_hap_qual, r2_hap_seq, r2_hap_qual));
        }
    }
    let r1_pos = read1.pos() as u32;
    let r2_pos = read2.pos() as u32;
    let mut write_num = 0usize;
    let write_total = pairs_to_write.len();
    let r1_rev = read1.is_reverse();
    let r2_rev = read2.is_reverse();
    let read_name_str = String::from_utf8_lossy(read_name);
    let mut name_buf: Vec<u8> = Vec::with_capacity(read_name_str.len() + 48);
    let mut seq_buf: Vec<u8> = Vec::new();
    let mut qual_buf: Vec<u8> = Vec::new();
    let mut int_buf = itoa::Buffer::new();

    for (r1_hap_seq, r1_hap_qual, r2_hap_seq, r2_hap_qual) in pairs_to_write {
        write_num += 1;
        stats.haplotypes_generated += 2;

        name_buf.clear();
        name_buf.extend_from_slice(read_name_str.as_bytes());
        name_buf.extend_from_slice(b"_WASP_");
        name_buf.extend_from_slice(int_buf.format(r1_pos).as_bytes());
        name_buf.push(b'_');
        name_buf.extend_from_slice(int_buf.format(r2_pos).as_bytes());
        name_buf.push(b'_');
        name_buf.extend_from_slice(int_buf.format(write_num).as_bytes());
        name_buf.push(b'_');
        name_buf.extend_from_slice(int_buf.format(write_total).as_bytes());

        write_oriented_fastq_record_buffered(
            r1_writer,
            &name_buf,
            &r1_hap_seq,
            &r1_hap_qual,
            r1_rev,
            &mut seq_buf,
            &mut qual_buf,
        )?;
        write_oriented_fastq_record_buffered(
            r2_writer,
            &name_buf,
            &r2_hap_seq,
            &r2_hap_qual,
            r2_rev,
            &mut seq_buf,
            &mut qual_buf,
        )?;
    }

    Ok(())
}

/// Remap single-end reads for a chromosome with multi-sample support (Commit A4)
pub fn swap_alleles_for_chrom_multi_single(
    bam_path: &str,
    variants: &MultiSampleVariants,
    chrom: &str,
    out_fq: &str,
    max_seqs: usize,
) -> Result<MultiSampleRemapStats> {
    use rustc_hash::FxHashSet;

    let mut bam = bam::IndexedReader::from_path(bam_path).context("Failed to open BAM file")?;
    bam.set_threads(2).ok();

    let mut stats = MultiSampleRemapStats::default();
    let header = bam.header().clone();
    let tid = match header.tid(chrom.as_bytes()) {
        Some(t) => t,
        None => return Ok(stats),
    };
    bam.fetch(tid as i32)
        .context("Failed to fetch chromosome")?;

    let fq_file = std::fs::File::create(out_fq).context("Failed to create single-end FASTQ")?;
    let mut fq_writer = BufWriter::with_capacity(1024 * 1024, fq_file);

    let mut seen_qnames: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut corrupt_qnames: FxHashSet<Vec<u8>> = FxHashSet::default();
    let mut staged: FxHashMap<Vec<u8>, Vec<(Vec<u8>, Vec<u8>, Vec<u8>, bool)>> =
        FxHashMap::default();
    let mut read = bam::Record::new();
    let mut orig_seq: Vec<u8> = Vec::new();
    let mut int_buf = itoa::Buffer::new();

    while let Some(result) = bam.read(&mut read) {
        result.context("Failed to read BAM record")?;
        if read.is_secondary() || read.is_supplementary() {
            stats.reads_discarded += 1;
            continue;
        }
        if read.is_unmapped() || read.is_paired() {
            stats.reads_discarded += 1;
            continue;
        }
        let qname_slice = read.qname();
        if corrupt_qnames.contains(qname_slice) {
            stats.reads_discarded += 1;
            continue;
        }
        if seen_qnames.contains(qname_slice) {
            if let Some(prev) = staged.remove(qname_slice) {
                stats.haplotypes_generated = stats.haplotypes_generated.saturating_sub(prev.len());
                stats.pairs_processed = stats.pairs_processed.saturating_sub(1);
            }
            corrupt_qnames.insert(qname_slice.to_vec());
            stats.reads_discarded += 2;
            continue;
        }
        let read_name = qname_slice.to_vec();
        seen_qnames.insert(read_name.clone());
        stats.pairs_processed += 1;

        let read_variants = match variants.get(qname_slice) {
            Some(v) if !v.is_empty() => v,
            _ => continue,
        };
        stats.pairs_with_variants += 1;

        let mut sorted: smallvec::SmallVec<[&VariantSpanMulti; 8]> = read_variants.iter().collect();
        sorted.sort_unstable_by_key(|v| (v.vcf_start, v.vcf_stop));

        let haplotypes = fragment_haplotypes_borrowed(&sorted, max_seqs.saturating_add(1));
        if haplotypes.is_empty() {
            continue;
        }

        crate::seq_decode::decode_seq_into(&read, &mut orig_seq);
        let qual = read.qual();
        let Ok(positions) =
            resolve_variant_positions_for_read(&read, orig_seq.len(), qual.len(), &sorted)
        else {
            continue;
        };

        let mut haps_to_write = Vec::with_capacity(haplotypes.len().min(max_seqs));
        for alleles in haplotypes {
            if haps_to_write.len() == max_seqs {
                break;
            }
            let (h_seq, h_qual) =
                apply_resolved_substitutions(&orig_seq, qual, &positions, &alleles);
            if h_seq != orig_seq {
                haps_to_write.push((h_seq, h_qual));
            }
        }
        if haps_to_write.is_empty() {
            continue;
        }

        let r_pos = read.pos() as u32;
        let write_total = haps_to_write.len();
        let is_rev = read.is_reverse();
        let read_name_str = String::from_utf8_lossy(&read_name);
        let mut entries = Vec::with_capacity(write_total);
        for (idx, (h_seq, h_qual)) in haps_to_write.into_iter().enumerate() {
            stats.haplotypes_generated += 1;
            let mut new_name = Vec::with_capacity(read_name_str.len() + 32);
            new_name.extend_from_slice(read_name_str.as_bytes());
            new_name.extend_from_slice(b"_WASP_");
            new_name.extend_from_slice(int_buf.format(r_pos).as_bytes());
            new_name.extend_from_slice(b"_0_");
            new_name.extend_from_slice(int_buf.format(idx + 1).as_bytes());
            new_name.push(b'_');
            new_name.extend_from_slice(int_buf.format(write_total).as_bytes());
            entries.push((new_name, h_seq, h_qual, is_rev));
        }
        staged.insert(read_name, entries);
    }

    let mut seq_buf: Vec<u8> = Vec::new();
    let mut qual_buf: Vec<u8> = Vec::new();
    for (_qn, entries) in staged {
        for (new_name, h_seq, h_qual, is_rev) in entries {
            write_oriented_fastq_record_buffered(
                &mut fq_writer,
                &new_name,
                &h_seq,
                &h_qual,
                is_rev,
                &mut seq_buf,
                &mut qual_buf,
            )?;
        }
    }
    fq_writer.flush()?;
    Ok(stats)
}

fn write_oriented_fastq_record_buffered<W: Write>(
    writer: &mut BufWriter<W>,
    name: &[u8],
    seq: &[u8],
    qual: &[u8],
    reverse: bool,
    seq_buf: &mut Vec<u8>,
    qual_buf: &mut Vec<u8>,
) -> Result<()> {
    writer.write_all(b"@")?;
    writer.write_all(name)?;
    writer.write_all(b"\n")?;
    if reverse {
        seq_buf.clear();
        seq_buf.reserve(seq.len());
        for &base in seq.iter().rev() {
            seq_buf.push(match base {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                _ => b'N',
            });
        }
        writer.write_all(seq_buf)?;
        writer.write_all(b"\n+\n")?;
        qual_buf.clear();
        qual_buf.reserve(qual.len());
        for &q in qual.iter().rev() {
            qual_buf.push(q + 33);
        }
        writer.write_all(qual_buf)?;
        writer.write_all(b"\n")?;
    } else {
        writer.write_all(seq)?;
        writer.write_all(b"\n+\n")?;
        qual_buf.clear();
        qual_buf.reserve(qual.len());
        for &q in qual {
            qual_buf.push(q + 33);
        }
        writer.write_all(qual_buf)?;
        writer.write_all(b"\n")?;
    }
    Ok(())
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;

    #[test]
    fn test_numeric_genotypes_resolve_to_variant_alleles() {
        let mut file = tempfile::NamedTempFile::new().unwrap();
        writeln!(
            file,
            "chr1\t100\t120\tread/1\t60\t+\tchr1\t105\t106\tA\tG\t0|1\tG|A"
        )
        .unwrap();
        let variants = parse_intersect_bed_multi(file.path(), 2).unwrap();
        assert_eq!(
            variants[b"read".as_slice()][0].sample_alleles,
            vec![("A".into(), "G".into()), ("G".into(), "A".into())]
        );
    }

    #[test]
    fn allele_case_cannot_consume_the_swap_budget() {
        let mut file = tempfile::NamedTempFile::new().unwrap();
        writeln!(
            file,
            "chr1\t100\t120\tread/1\t60\t+\tchr1\t105\t106\ta\tg\t0|1\tA|G"
        )
        .unwrap();
        let variants = parse_intersect_bed_multi(file.path(), 2).unwrap();
        let v = &variants[b"read".as_slice()][0];
        assert_eq!(v.sample_alleles[0], ("A".into(), "G".into()));
        assert_eq!(v.sample_alleles[0], v.sample_alleles[1]);
    }

    #[test]
    fn duplicate_intersections_must_agree_on_resolved_alleles() {
        for (first, second) in [("0|1", "1|0"), ("1|0", "0|1"), ("0|1", "A|G")] {
            let mut file = tempfile::NamedTempFile::new().unwrap();
            for gt in [first, second] {
                writeln!(
                    file,
                    "chr1\t100\t120\tread/1\t60\t+\tchr1\t105\t106\tA\tG\t0|0\t{gt}"
                )
                .unwrap();
            }
            let result = parse_intersect_bed_multi(file.path(), 2);
            if second == "A|G" {
                assert_eq!(result.unwrap()[b"read".as_slice()].len(), 1);
            } else {
                let err = result.unwrap_err();
                assert!(err.is::<ConflictingGenotypes>());
                assert!(err.to_string().contains("chr1:106"));
            }
        }
    }

    #[test]
    fn test_pair_haplotypes_share_columns_and_restore_fastq_orientation() {
        use rust_htslib::bam::{
            record::{Cigar, CigarString},
            Record,
        };
        let make = |flag| {
            let mut read = Record::new();
            read.set(
                b"pair",
                Some(&CigarString(vec![Cigar::Match(20)])),
                &[b'A'; 20],
                &(0..20).collect::<Vec<u8>>(),
            );
            read.set_flags(flag);
            read.set_pos(0);
            read
        };
        let first = make(99);
        let second = make(147);
        // Three joint columns: (A,A), (G,A), (A,T). Independent mate
        // deduplication would incorrectly zip (A,A), (G,T), losing a pair.
        let v1 = make_test_variant(5, vec![("A", "G"), ("A", "G")]);
        let mut v2 = make_test_variant(5, vec![("A", "A"), ("T", "A")]);
        v2.mate = 2;
        let render = |variants: Vec<VariantSpanMulti>, cap| {
            let variants = FxHashMap::from_iter([(b"pair".to_vec(), variants)]);
            let mut r1 = BufWriter::new(Vec::new());
            let mut r2 = BufWriter::new(Vec::new());
            let mut stats = MultiSampleRemapStats::default();
            process_read_pair_multi(
                &first, &second, &variants, &mut r1, &mut r2, &mut stats, cap,
            )
            .unwrap();
            (
                String::from_utf8(r1.into_inner().unwrap()).unwrap(),
                String::from_utf8(r2.into_inner().unwrap()).unwrap(),
            )
        };
        let mut reversed = vec![v1.clone(), v2.clone()];
        for variant in &mut reversed {
            variant.sample_alleles.reverse();
        }
        let forward = vec![v1, v2];
        let limited = render(forward.clone(), 1);
        assert_eq!(limited, render(reversed.clone(), 1));
        reversed.reverse();
        assert_eq!(limited, render(reversed.clone(), 1));
        assert_eq!(limited.0.lines().count(), 4);
        assert!(limited.0.lines().next().unwrap().ends_with("_1_1"));
        let complete = render(forward, 2);
        assert_eq!(complete, render(reversed, 2));
        let (r1, r2) = complete;
        let first_lines: Vec<_> = r1.lines().collect();
        let second_lines: Vec<_> = r2.lines().collect();
        assert_eq!(first_lines.len(), 8);
        assert_eq!(second_lines.len(), 8);
        assert_eq!(first_lines[1], "AAAAAAAAAAAAAAAAAAAA");
        assert_eq!(first_lines[5], "AAAAAGAAAAAAAAAAAAAA");
        assert_eq!(second_lines[1], "TTTTTTTTTTTTTTATTTTT");
        assert_eq!(second_lines[5], "TTTTTTTTTTTTTTTTTTTT");
        assert_eq!(second_lines[3], "43210/.-,+*)('&%$#\"!");
        assert!(first_lines[0].ends_with("_1_2"));
        assert!(first_lines[4].ends_with("_2_2"));
    }

    fn make_test_variant(vcf_start: u32, sample_alleles: Vec<(&str, &str)>) -> VariantSpanMulti {
        VariantSpanMulti {
            chrom: "chr1".to_string(),
            start: 0,
            stop: 100,
            vcf_start,
            vcf_stop: vcf_start + 1,
            mate: 1,
            ref_allele: "A".to_string(),
            alt_allele: "G".to_string(),
            phase_sets: vec![None; sample_alleles.len()],
            sample_alleles: sample_alleles
                .into_iter()
                .map(|(a, b)| (a.to_string(), b.to_string()))
                .collect(),
        }
    }

    #[test]
    fn phase_blocks_are_donor_local_and_repeat_across_mates() {
        let mut sites = vec![
            make_test_variant(10, vec![("T", "A"), ("T", "A")]),
            make_test_variant(20, vec![("C", "G"), ("C", "G")]),
            make_test_variant(30, vec![("G", "C"), ("G", "C")]),
        ];
        sites[0].phase_sets = vec![Some(3), Some(3)];
        sites[1].phase_sets = vec![Some(8), Some(3)];
        sites[2].phase_sets = vec![Some(3), Some(3)];
        sites[2].mate = 2;
        let observed = |spans: &[VariantSpanMulti], n| {
            fragment_haplotypes(&spans.iter().collect::<Vec<_>>(), n)
                .into_iter()
                .map(|s| s.concat())
                .collect::<Vec<_>>()
        };
        assert_eq!(observed(&sites, 8), ["ACC", "AGC", "TCG", "TGG"]);
        assert_eq!(observed(&sites, 2), ["ACC", "AGC"]);
        // Combining two donors must not create a novel cross-donor haplotype.
        sites[1].phase_sets[0] = Some(3);
        sites[1].sample_alleles[1] = ("A".into(), "A".into());
        assert_eq!(observed(&sites, 8), ["AAC", "AGC", "TAG", "TCG"]);
    }

    #[test]
    fn many_blocks_respect_the_requested_budget() {
        let sites = (0..100)
            .map(|pos| {
                let mut v = make_test_variant(pos, vec![("T", "A")]);
                v.phase_sets[0] = Some(pos);
                v
            })
            .collect::<Vec<_>>();
        let spans = sites.iter().collect::<Vec<_>>();
        let first = fragment_haplotypes(&spans, 3);
        let tails: Vec<_> = first.iter().map(|s| s[98..].concat()).collect();
        assert_eq!(tails, ["AA", "AT", "TA"]);
        assert!(legacy_haplotypes(&spans).is_err());
    }

    #[test]
    fn test_generate_unique_haplotype_columns_single_variant() {
        // Two samples at one position: Sample1=A|G, Sample2=A|T
        // Columns: col0=A, col1=G, col2=A, col3=T
        // Unique signatures: "A" (col0, col2), "G" (col1), "T" (col3)
        // After dedup: col0=A, col1=G, col3=T (3 unique)
        let variant = make_test_variant(10, vec![("A", "G"), ("A", "T")]);
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        let unique_cols = fragment_haplotypes(&variants, 64);

        // 4 columns (2 samples * 2), but "A" appears twice, so 3 unique
        assert_eq!(unique_cols.len(), 3);

        let allele_sets: HashSet<Vec<String>> = unique_cols.into_iter().collect();
        assert!(allele_sets.contains(&vec!["A".to_string()]));
        assert!(allele_sets.contains(&vec!["G".to_string()]));
        assert!(allele_sets.contains(&vec!["T".to_string()]));
    }

    #[test]
    fn test_generate_unique_haplotype_columns_two_variants_same_pattern() {
        // Two samples, two variants
        // Sample1: pos10=A|G, pos20=C|T  → col0="AC", col1="GT"
        // Sample2: pos10=A|G, pos20=C|T  → col2="AC", col3="GT" (same as Sample1!)
        // Unique: only 2 patterns ("AC" and "GT")
        let v1 = make_test_variant(10, vec![("A", "G"), ("A", "G")]);
        let v2 = make_test_variant(20, vec![("C", "T"), ("C", "T")]);

        let variants: Vec<&VariantSpanMulti> = vec![&v1, &v2];

        let unique_cols = fragment_haplotypes(&variants, 64);

        // Only 2 unique column patterns (not 4!)
        assert_eq!(unique_cols.len(), 2);

        let allele_sets: HashSet<Vec<String>> = unique_cols.into_iter().collect();
        assert!(allele_sets.contains(&vec!["A".to_string(), "C".to_string()]));
        assert!(allele_sets.contains(&vec!["G".to_string(), "T".to_string()]));
    }

    #[test]
    fn test_generate_unique_haplotype_columns_different_patterns() {
        // Two samples, two variants with different patterns
        // Sample1: pos10=A|G, pos20=C|T  → col0="AC", col1="GT"
        // Sample2: pos10=A|A, pos20=C|C  → col2="AC", col3="AC"
        // Unique: "AC" (col0,2,3), "GT" (col1) = 2 unique
        let v1 = make_test_variant(10, vec![("A", "G"), ("A", "A")]);
        let v2 = make_test_variant(20, vec![("C", "T"), ("C", "C")]);

        let variants: Vec<&VariantSpanMulti> = vec![&v1, &v2];

        let unique_cols = fragment_haplotypes(&variants, 64);

        // 2 unique patterns
        assert_eq!(unique_cols.len(), 2);

        let allele_sets: HashSet<Vec<String>> = unique_cols.into_iter().collect();
        assert!(allele_sets.contains(&vec!["A".to_string(), "C".to_string()]));
        assert!(allele_sets.contains(&vec!["G".to_string(), "T".to_string()]));
    }

    #[test]
    fn test_unique_allele_vectors() {
        // Same as test_generate_unique_haplotype_columns_single_variant
        let variant = make_test_variant(10, vec![("A", "G"), ("A", "T")]);
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        let combos = fragment_haplotypes(&variants, 64);

        assert_eq!(combos.len(), 3);

        let combo_set: HashSet<Vec<String>> = combos.into_iter().collect();
        assert!(combo_set.contains(&vec!["A".to_string()]));
        assert!(combo_set.contains(&vec!["G".to_string()]));
        assert!(combo_set.contains(&vec!["T".to_string()]));
    }

    #[test]
    #[allow(deprecated)]
    fn test_apply_snp_substitution() {
        let variant = make_test_variant(5, vec![("A", "G")]);
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        let seq = b"AAAAAAAAA".to_vec(); // Position 5 is 'A'
        let qual = vec![30; 9];
        let alleles = vec!["G".to_string()];

        let (new_seq, _new_qual) =
            apply_allele_substitutions(&seq, &qual, &variants, &alleles, 0).unwrap();

        assert_eq!(&new_seq, b"AAAAAGAAA"); // Position 5 changed to G
    }

    #[test]
    fn test_generate_multi_sample_sequences() {
        let variant = make_test_variant(2, vec![("A", "G"), ("A", "T")]);
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        let seq = b"AAAAAAA".to_vec();
        let qual = vec![30; 7];

        #[allow(deprecated)]
        let results = generate_multi_sample_sequences(&seq, &qual, &variants, 0).unwrap();

        // Should have 3 unique sequences (unique columns: A, G, T)
        assert_eq!(results.len(), 3);

        let seqs: HashSet<Vec<u8>> = results.into_iter().map(|(s, _)| s).collect();
        assert!(seqs.iter().any(|seq| seq == b"AAAAAAA")); // A at pos 2
        assert!(seqs.iter().any(|seq| seq == b"AAGAAAA")); // G at pos 2
        assert!(seqs.iter().any(|seq| seq == b"AATAAAA")); // T at pos 2
    }

    // ========================================================================
    // CIGAR-Aware INDEL Tests
    // ========================================================================

    fn make_position_maps(
        positions: &[(i64, usize)],
    ) -> (FxHashMap<i64, usize>, FxHashMap<i64, usize>) {
        let left: FxHashMap<i64, usize> = positions.iter().cloned().collect();
        let right: FxHashMap<i64, usize> = positions.iter().cloned().collect();
        (left, right)
    }

    #[test]
    fn test_cigar_aware_snp_substitution() {
        // Test SNP substitution with CIGAR-aware function
        let mut variant = make_test_variant(5, vec![("A", "G")]);
        variant.ref_allele = "A".to_string();
        variant.alt_allele = "G".to_string();
        variant.vcf_stop = 6; // end = start + 1 for SNP
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        let seq = b"AAAAAAAAA".to_vec();
        let qual = vec![30; 9];
        let alleles = vec!["G".to_string()];

        // Create position maps: simple 1:1 mapping (no CIGAR complexity)
        let (ref2q_left, ref2q_right) = make_position_maps(&[
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (4, 4),
            (5, 5),
            (6, 6),
            (7, 7),
            (8, 8),
        ]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .unwrap();

        assert_eq!(&new_seq, b"AAAAAGAAA"); // Position 5 changed to G
        assert_eq!(new_qual.len(), 9); // Same length
    }

    #[test]
    fn test_cigar_aware_deletion_substitution() {
        // Test deletion: ACG -> A (remove 2 bases)
        let mut variant = make_test_variant(3, vec![("ACG", "A")]);
        variant.ref_allele = "ACG".to_string();
        variant.alt_allele = "A".to_string();
        variant.vcf_stop = 6; // end = start + 3
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        // Sequence: AAACGAAAA (9 bases)
        //              ^^^ variant at positions 3-5
        let seq = b"AAACGAAAA".to_vec();
        let qual = vec![30; 9];
        let alleles = vec!["A".to_string()]; // Delete CG

        // Simple 1:1 position mapping
        let (ref2q_left, ref2q_right) = make_position_maps(&[
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (4, 4),
            (5, 5),
            (6, 6),
            (7, 7),
            (8, 8),
        ]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .unwrap();

        // After deletion: AAA + A + AAAA = AAAAAAA (7 bases)
        assert_eq!(&new_seq, b"AAAAAAA");
        assert_eq!(new_qual.len(), 7);
    }

    #[test]
    fn test_cigar_aware_insertion_substitution() {
        // Test insertion: A -> ACGT (insert 3 bases)
        let mut variant = make_test_variant(3, vec![("A", "ACGT")]);
        variant.ref_allele = "A".to_string();
        variant.alt_allele = "ACGT".to_string();
        variant.vcf_stop = 4; // end = start + 1
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        // Sequence: AAAAAAA (7 bases, positions 0-6)
        let seq = b"AAAAAAA".to_vec();
        let qual = vec![30; 7];
        let alleles = vec!["ACGT".to_string()]; // Replace A with ACGT

        // Simple 1:1 position mapping
        let (ref2q_left, ref2q_right) =
            make_position_maps(&[(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6)]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .unwrap();

        // Segmentation:
        // - Before (pos 0-2): "AAA" (3 chars)
        // - Variant (pos 3): "A" -> replaced with "ACGT" (4 chars)
        // - After (pos 4-6): "AAA" (3 chars)
        // Final: "AAA" + "ACGT" + "AAA" = "AAAACGTAAA" (10 chars)
        assert_eq!(&new_seq, b"AAAACGTAAA");
        assert_eq!(new_qual.len(), 10);

        // Check that quality scores for inserted bases are Q30 (default)
        // Original qual at pos 3 goes to new pos 3, extra bases at 4, 5, 6
        assert_eq!(new_qual[4], 30); // C quality (extra)
        assert_eq!(new_qual[5], 30); // G quality (extra)
        assert_eq!(new_qual[6], 30); // T quality (extra)
    }

    #[test]
    fn test_cigar_aware_with_deletion_in_cigar() {
        // Simulate a read with a 2bp deletion in CIGAR at position 5-6
        // Read sequence: AAAAABBBBB (10 bp)
        // Reference:     AAAAA--BBBBB (positions 0-4, skip 5-6, then 7-11)
        //
        // For a variant at ref position 7, the query position should be 5 (not 7!)

        let mut variant = make_test_variant(7, vec![("B", "X")]);
        variant.ref_allele = "B".to_string();
        variant.alt_allele = "X".to_string();
        variant.vcf_stop = 8;
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        // Read sequence (no gap - deletions are in reference, not read)
        let seq = b"AAAAABBBBB".to_vec();
        let qual = vec![30; 10];
        let alleles = vec!["X".to_string()];

        // Position mapping accounting for deletion at ref 5-6
        // ref 0-4 -> query 0-4 (1:1)
        // ref 5-6 -> deleted (mapped to flanking: 4 for left, 5 for right)
        // ref 7-11 -> query 5-9 (shifted by 2)
        let (ref2q_left, ref2q_right) = make_position_maps(&[
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (4, 4),
            // ref 5-6 would be deleted - but we need them for flanking
            (7, 5),
            (8, 6),
            (9, 7),
            (10, 8),
            (11, 9),
        ]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .unwrap();

        // The variant at ref 7 should map to query position 5
        // So sequence should be AAAAAXBBBB
        assert_eq!(&new_seq, b"AAAAAXBBBB");
        assert_eq!(new_qual.len(), 10);
    }

    #[test]
    fn reject_ambiguous_and_overlapping_snv_projections() {
        let first = make_test_variant(1, vec![("A", "G")]);
        let second = make_test_variant(2, vec![("A", "C")]);
        for (left, right) in [(1, 1), (1, 2), (3, 2), (4, 4)] {
            let result = apply_allele_substitutions_cigar_aware(
                b"AAAA",
                &[35; 4],
                &[&first, &second],
                &["G".into(), "C".into()],
                &FxHashMap::from_iter([(1, 1), (2, left)]),
                &FxHashMap::from_iter([(1, 1), (2, right)]),
            );
            assert!(result.is_err());
        }
    }

    #[test]
    fn test_cigar_aware_multiple_variants() {
        // Two SNPs at ref positions 2 and 6
        let mut v1 = make_test_variant(2, vec![("A", "G")]);
        v1.ref_allele = "A".to_string();
        v1.alt_allele = "G".to_string();
        v1.vcf_stop = 3;

        let mut v2 = make_test_variant(6, vec![("A", "T")]);
        v2.ref_allele = "A".to_string();
        v2.alt_allele = "T".to_string();
        v2.vcf_stop = 7;

        let variants: Vec<&VariantSpanMulti> = vec![&v1, &v2];

        let seq = b"AAAAAAAAA".to_vec();
        let qual = vec![30; 9];
        let alleles = vec!["G".to_string(), "T".to_string()];

        let (ref2q_left, ref2q_right) = make_position_maps(&[
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (4, 4),
            (5, 5),
            (6, 6),
            (7, 7),
            (8, 8),
        ]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .unwrap();

        // Positions 2 and 6 changed
        assert_eq!(&new_seq, b"AAGAAATAA");
        assert_eq!(new_qual.len(), 9);
    }

    // ========================================================================
    // Phased Output Comparison Tests
    // ========================================================================
    // These tests verify that CIGAR-aware allele substitution produces
    // the correct phased output sequences for various variant types.

    #[test]
    fn test_phased_snp_ref_to_alt() {
        // Given: A read with sequence "AAAAAAA" (7 bp)
        // And: A SNP at position 3 where REF=A, ALT=G
        // When: We apply the ALT allele
        // Then: The output should be "AAAGAAA"

        let seq = b"AAAAAAA".to_vec();
        let qual = vec![30u8; 7];

        let mut variant = make_test_variant(3, vec![("A", "G")]);
        variant.ref_allele = "A".to_string();
        variant.alt_allele = "G".to_string();
        variant.vcf_stop = 4;
        let variants: Vec<&VariantSpanMulti> = vec![&variant];
        let alleles = vec!["G".to_string()];

        let (ref2q_left, ref2q_right) =
            make_position_maps(&[(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6)]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .expect("Substitution should succeed");

        assert_eq!(&new_seq, b"AAAGAAA", "SNP substitution at position 3: A->G");
        assert_eq!(new_qual.len(), 7, "Quality length unchanged for SNP");
    }

    #[test]
    fn test_phased_snp_keeps_ref() {
        // Given: A read with sequence "AAAGAAA" (7 bp)
        // And: A SNP at position 3 where REF=A, ALT=G
        // When: We apply the REF allele
        // Then: The output should be "AAAAAAA"

        let seq = b"AAAGAAA".to_vec();
        let qual = vec![30u8; 7];

        let mut variant = make_test_variant(3, vec![("A", "G")]);
        variant.ref_allele = "A".to_string();
        variant.alt_allele = "G".to_string();
        variant.vcf_stop = 4;
        let variants: Vec<&VariantSpanMulti> = vec![&variant];
        let alleles = vec!["A".to_string()]; // Keep REF

        let (ref2q_left, ref2q_right) =
            make_position_maps(&[(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6)]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .expect("Substitution should succeed");

        assert_eq!(
            &new_seq, b"AAAAAAA",
            "REF allele A replaces G at position 3"
        );
        assert_eq!(new_qual.len(), 7, "Quality length unchanged for SNP");
    }

    #[test]
    fn test_phased_deletion_cgt_to_c() {
        // Given: A read with sequence "AAACGTAAA" (9 bp)
        // And: A deletion at positions 3-5 where REF=CGT, ALT=C
        // When: We apply the ALT allele (deletion)
        // Then: The output should be "AAACAAA" (7 bp)

        let seq = b"AAACGTAAA".to_vec();
        let qual = vec![30u8; 9];

        let mut variant = make_test_variant(3, vec![("CGT", "C")]);
        variant.ref_allele = "CGT".to_string();
        variant.alt_allele = "C".to_string();
        variant.vcf_stop = 6;
        let variants: Vec<&VariantSpanMulti> = vec![&variant];
        let alleles = vec!["C".to_string()];

        let (ref2q_left, ref2q_right) = make_position_maps(&[
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (4, 4),
            (5, 5),
            (6, 6),
            (7, 7),
            (8, 8),
        ]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .expect("Substitution should succeed");

        assert_eq!(&new_seq, b"AAACAAA", "Deletion CGT->C at position 3");
        assert_eq!(
            new_qual.len(),
            7,
            "Quality length reduced by 2 for deletion"
        );
    }

    #[test]
    fn test_phased_insertion_a_to_acgt() {
        // Given: A read with sequence "AAAAAAA" (7 bp)
        // And: An insertion at position 3 where REF=A, ALT=ACGT
        // When: We apply the ALT allele (insertion)
        // Then: The output should be "AAAACGTAAA" (10 bp)

        let seq = b"AAAAAAA".to_vec();
        let qual = vec![30u8; 7];

        let mut variant = make_test_variant(3, vec![("A", "ACGT")]);
        variant.ref_allele = "A".to_string();
        variant.alt_allele = "ACGT".to_string();
        variant.vcf_stop = 4;
        let variants: Vec<&VariantSpanMulti> = vec![&variant];
        let alleles = vec!["ACGT".to_string()];

        let (ref2q_left, ref2q_right) =
            make_position_maps(&[(0, 0), (1, 1), (2, 2), (3, 3), (4, 4), (5, 5), (6, 6)]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .expect("Substitution should succeed");

        assert_eq!(&new_seq, b"AAAACGTAAA", "Insertion A->ACGT at position 3");
        assert_eq!(
            new_qual.len(),
            10,
            "Quality length increased by 3 for insertion"
        );
    }

    #[test]
    fn test_expected_phased_haplotypes() {
        // Integration test: Given a heterozygous variant with phased genotype 0|1,
        // verify that haplotype 1 (REF) and haplotype 2 (ALT) are generated correctly.

        // Scenario: Read covers variant C>T at position 5
        // Input read: "AAAAACAAAA" (has REF allele C at position 5)
        // Expected hap1 (REF): "AAAAACAAAA"
        // Expected hap2 (ALT): "AAAAATAAAA"

        let seq = b"AAAAACAAAA".to_vec();
        let qual = vec![30u8; 10];

        let mut variant = make_test_variant(5, vec![("C", "T")]);
        variant.ref_allele = "C".to_string();
        variant.alt_allele = "T".to_string();
        variant.vcf_stop = 6;
        let variants: Vec<&VariantSpanMulti> = vec![&variant];

        let (ref2q_left, ref2q_right) = make_position_maps(&[
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (4, 4),
            (5, 5),
            (6, 6),
            (7, 7),
            (8, 8),
            (9, 9),
        ]);

        // Haplotype 1: REF allele
        let hap1_alleles = vec!["C".to_string()];
        let (hap1_seq, _) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &hap1_alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .expect("Haplotype 1 substitution should succeed");

        // Haplotype 2: ALT allele
        let hap2_alleles = vec!["T".to_string()];
        let (hap2_seq, _) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &hap2_alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .expect("Haplotype 2 substitution should succeed");

        assert_eq!(
            &hap1_seq, b"AAAAACAAAA",
            "Haplotype 1 (REF) has C at position 5"
        );
        assert_eq!(
            &hap2_seq, b"AAAAATAAAA",
            "Haplotype 2 (ALT) has T at position 5"
        );
    }

    #[test]
    fn test_indel_coordinate_shift_with_deletion() {
        // Test that variants downstream of a deletion are correctly placed
        // even when query coordinates differ from reference coordinates.

        // Scenario: Read with deletion in CIGAR (5M2D5M)
        // Read sequence: "AAAAABBBBB" (10 bp aligned to 12 ref bp due to deletion)
        // Variant at ref position 7 should map to query position 5.

        let seq = b"AAAAABBBBB".to_vec();
        let qual = vec![30u8; 10];

        let mut variant = make_test_variant(7, vec![("B", "X")]);
        variant.ref_allele = "B".to_string();
        variant.alt_allele = "X".to_string();
        variant.vcf_stop = 8;
        let variants: Vec<&VariantSpanMulti> = vec![&variant];
        let alleles = vec!["X".to_string()];

        // Position mapping with deletion at ref 5-6
        let (ref2q_left, ref2q_right) = make_position_maps(&[
            (0, 0),
            (1, 1),
            (2, 2),
            (3, 3),
            (4, 4),
            (7, 5),
            (8, 6),
            (9, 7),
            (10, 8),
            (11, 9),
        ]);

        let (new_seq, new_qual) = apply_allele_substitutions_cigar_aware(
            &seq,
            &qual,
            &variants,
            &alleles,
            &ref2q_left,
            &ref2q_right,
        )
        .expect("Substitution should succeed");

        assert_eq!(
            &new_seq, b"AAAAAXBBBB",
            "Variant at ref 7 substitutes at query 5"
        );
        assert_eq!(new_qual.len(), 10, "Quality length unchanged");
    }
}
