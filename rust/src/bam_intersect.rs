//! BAM-BED Intersect - Fast read-variant intersection using coitrees
//!
//! Replaces pybedtools intersect with 50-100x faster Rust implementation.
//! Uses coitrees van Emde Boas layout for cache-efficient interval queries.
//!
//! # Performance Optimizations
//! - Index-based metadata: 12-byte tree nodes (vs 112 bytes) = 9x cache efficiency
//! - AVX2 SIMD: ~2x speedup on tree queries (when compiled with target-cpu=native)
//! - SortedQuerent: 2-5x speedup for sorted BAM files
//!
//! # Expected Speedup
//! - 20M reads: 152s (pybedtools) -> ~2-3s (coitrees+AVX2) = 50-75x faster

use anyhow::{Context, Result};
use coitrees::{
    COITree, COITreeSortedQuerent, GenericInterval, IntervalNode, IntervalTree, SortedQuerent,
};
use rayon::prelude::*;
use rust_htslib::bam::ext::BamRecordExtensions;
use rust_htslib::{bam, bam::Read as BamRead};
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

#[inline]
fn interval_index(interval: &impl GenericInterval<u32>) -> u32 {
    *interval.metadata()
}

// ============================================================================
// Data Structures
// ============================================================================

/// Variant metadata - stored separately from tree for cache efficiency
///
/// Contains all information needed to reconstruct pybedtools output format
#[derive(Clone, Debug)]
pub struct VariantInfo {
    /// Chromosome name (for output)
    pub chrom: String,
    /// Variant start position (0-based)
    pub start: u32,
    /// Variant end position (exclusive)
    pub stop: u32,
    /// Reference allele
    pub ref_allele: String,
    /// Alternate allele
    pub alt_allele: String,
    /// Phased genotype (e.g., "C|T")
    pub genotype: String,
}

/// Per-chromosome interval tree storing indices (not full data)
///
/// Using u32 indices instead of VariantInfo enables:
/// - AVX2 SIMD support (u32 is Copy + Default)
/// - 12-byte nodes vs 112-byte nodes = 9x better cache density
/// - Faster tree traversal for the 90% of reads with no overlaps
pub type VariantTree = COITree<u32, u32>;
pub type ChromTrees = FxHashMap<String, VariantTree>;

/// Combined storage: variants vector + per-chromosome interval trees
///
/// Trees store indices into the variants vector, enabling:
/// - Tiny tree nodes for fast traversal
/// - Full variant data only accessed on matches
pub struct VariantStore {
    /// All variants in a contiguous vector (cache-friendly for sequential access)
    pub variants: Vec<VariantInfo>,
    /// Per-chromosome interval trees with u32 indices as metadata
    pub trees: ChromTrees,
}

// ============================================================================
// Core Functions
// ============================================================================

/// Build variant store from BED file
///
/// # BED Format Expected (from vcf_to_bed output)
/// ```text
/// chrom  start  stop  ref  alt  GT
/// chr10  87400  87401  C   T    C|T
/// ```
///
/// # Arguments
/// * `bed_path` - Path to variant BED file
///
/// # Returns
/// VariantStore with variants vector and per-chromosome trees
///
/// # Performance
/// - Parsing: ~0.5s for 2M variants
/// - Tree construction: ~0.3s for 2M variants
/// - Memory: ~23MB for trees + ~200MB for variant data (2M variants)
pub fn build_variant_store(bed_path: &str) -> Result<VariantStore> {
    let file = File::open(bed_path).context("Failed to open BED file")?;
    let mut reader = BufReader::with_capacity(1024 * 1024, file); // 1MB buffer

    // Store all variants in a vector
    let mut variants: Vec<VariantInfo> = Vec::new();

    // Collect interval nodes per chromosome (storing indices)
    let mut chrom_intervals: FxHashMap<String, Vec<IntervalNode<u32, u32>>> = FxHashMap::default();
    let mut line = String::with_capacity(256);

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.strip_suffix('\n').unwrap_or(&line);
        let trimmed = trimmed.strip_suffix('\r').unwrap_or(trimmed);

        // Skip comments and empty lines
        if trimmed.starts_with('#') || trimmed.trim().is_empty() {
            line.clear();
            continue;
        }

        let mut fields = trimmed.split('\t');
        let (Some(chrom_str), Some(start_s), Some(stop_s), Some(ref_s), Some(alt_s), Some(gt_s)) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        ) else {
            line.clear();
            continue; // Skip malformed lines
        };

        let start = start_s
            .parse::<u32>()
            .context("Failed to parse start position")?;
        let stop = stop_s
            .parse::<u32>()
            .context("Failed to parse stop position")?;

        // Store variant data
        let idx = variants.len() as u32;
        variants.push(VariantInfo {
            chrom: chrom_str.to_string(),
            start,
            stop,
            ref_allele: ref_s.to_string(),
            alt_allele: alt_s.to_string(),
            genotype: gt_s.to_string(),
        });

        // coitrees uses end-inclusive intervals, BED is half-open [start, stop)
        // Store the INDEX as metadata (not the full VariantInfo)
        let node = IntervalNode::new(start as i32, (stop - 1) as i32, idx);

        if let Some(nodes) = chrom_intervals.get_mut(chrom_str) {
            nodes.push(node);
        } else {
            chrom_intervals.insert(chrom_str.to_string(), vec![node]);
        }
        line.clear();
    }

    eprintln!("  Parsed {} variants from BED file", variants.len());

    // Build trees in parallel using rayon
    let chrom_list: Vec<_> = chrom_intervals.into_iter().collect();
    let trees_vec: Vec<_> = chrom_list
        .into_par_iter()
        .map(|(chrom, intervals)| {
            let interval_count = intervals.len();
            let tree = COITree::new(&intervals);
            eprintln!("    {chrom}: {interval_count} variants");
            (chrom, tree)
        })
        .collect();

    let trees: ChromTrees = trees_vec.into_iter().collect();

    Ok(VariantStore { variants, trees })
}

/// Intersect BAM reads with variant store, output bedtools-compatible format
///
/// Uses SortedQuerent for 2-5x speedup on sorted BAM files.
/// With AVX2 enabled, tree queries are ~2x faster.
///
/// # Arguments
/// * `bam_path` - Path to BAM file (should be sorted, indexed)
/// * `store` - VariantStore with trees and variant data
/// * `out_path` - Output file path
///
/// # Output Format (matches pybedtools wb=True, bed=True)
/// ```text
/// read_chrom  read_start  read_end  read_name/mate  mapq  strand  \
/// vcf_chrom   vcf_start   vcf_end   ref  alt  GT
/// ```
///
/// # Returns
/// Number of intersections written
///
/// # Performance
/// - Streams BAM: O(1) memory per read
/// - coitrees query: O(log n + k) per read
/// - Index lookup: O(1) per match
pub fn intersect_bam_with_store(
    bam_path: &str,
    store: &VariantStore,
    out_path: &str,
) -> Result<usize> {
    let mut bam = bam::Reader::from_path(bam_path).context("Failed to open BAM")?;

    // Enable multi-threaded BAM decompression (use all available threads)
    let num_threads = rayon::current_num_threads();
    bam.set_threads(num_threads).ok();

    let header = bam.header().clone();

    let out_file = File::create(out_path)?;
    let mut writer = BufWriter::with_capacity(1024 * 1024, out_file); // 1MB buffer

    let mut intersection_count = 0;
    let mut read_count = 0;
    let mut reads_with_overlaps = 0;

    // Build chromosome name lookup and direct tid-indexed querent/tree table (O(1) per read).
    let target_count = header.target_count() as usize;
    let mut tid_to_name: Vec<String> = Vec::with_capacity(target_count);
    let mut tid_querents: Vec<Option<(COITreeSortedQuerent<u32, u32>, &VariantTree)>> =
        Vec::with_capacity(target_count);
    for tid in 0..header.target_count() {
        let name = std::str::from_utf8(header.tid2name(tid))
            .unwrap_or("unknown")
            .to_string();
        let entry = store
            .trees
            .get(&name)
            .map(|tree| (SortedQuerent::new(tree), tree));
        tid_to_name.push(name);
        tid_querents.push(entry);
    }

    // Sequence reconstruction applies SNV edits from left to right. Interval
    // trees do not guarantee that order, regardless of how the GT is phased.
    // Retain the existing ordering policy for stores containing indels.
    let order_hits = store
        .variants
        .iter()
        .all(|v| v.ref_allele.len() == 1 && v.alt_allele.split(',').all(|alt| alt.len() == 1))
        || store
            .variants
            .iter()
            .any(|v| v.genotype.contains(['/', '@']));

    // Use read() with pre-allocated Record instead of records() iterator for better performance
    let mut read = bam::Record::new();
    let mut seen_indices: smallvec::SmallVec<[u32; 8]> = smallvec::SmallVec::new();
    let mut int_buf = itoa::Buffer::new();
    while let Some(result) = bam.read(&mut read) {
        result?;
        read_count += 1;

        // Skip unmapped, secondary, supplementary, or malformed paired flags
        if read.is_unmapped() || read.is_secondary() || read.is_supplementary() {
            continue;
        }
        if read.is_paired() && (read.is_first_in_template() == read.is_last_in_template()) {
            continue;
        }

        // O(1) direct tid lookup (zero chromosome string hashing per read)
        let tid = read.tid();
        if tid < 0 || tid as usize >= tid_querents.len() {
            continue;
        }
        let tid_idx = tid as usize;
        let (querent, tree) = match tid_querents[tid_idx].as_mut() {
            Some(entry) => entry,
            None => continue,
        };

        // Actual overlap queries inspect only non-RefSkip ('N') exon blocks so intronic SNVs are excluded.
        let blocks = crate::cigar_utils::exon_ref_blocks(&read);
        if blocks.is_empty() {
            continue;
        }

        seen_indices.clear();
        let (b0_start, b0_end) = blocks[0];
        querent.query(b0_start, b0_end, |node| {
            let idx = interval_index(node);
            if !seen_indices.contains(&idx) {
                seen_indices.push(idx);
            }
        });
        if blocks.len() > 1 {
            for &(bk_start, bk_end) in &blocks[1..] {
                tree.query(bk_start, bk_end, |node| {
                    let idx = interval_index(node);
                    if !seen_indices.contains(&idx) {
                        seen_indices.push(idx);
                    }
                });
            }
        }

        if seen_indices.is_empty() {
            continue;
        }
        if order_hits && seen_indices.len() > 1 {
            seen_indices.sort_unstable_by_key(|&idx| store.variants[idx as usize].start);
        }

        // Defer output metadata extraction until after confirming at least one overlap.
        let chrom_bytes = tid_to_name[tid_idx].as_bytes();
        let read_start = read.pos();
        let read_end = read.reference_end();
        let mate_suffix: &[u8] = if !read.is_paired() || read.is_first_in_template() {
            b"/1\t"
        } else {
            b"/2\t"
        };
        let strand_tab: &[u8] = if read.is_reverse() {
            b"\t-\t"
        } else {
            b"\t+\t"
        };
        let mapq = read.mapq();
        let read_name = String::from_utf8_lossy(read.qname());
        let read_name_bytes = read_name.as_bytes();

        reads_with_overlaps += 1;
        intersection_count += seen_indices.len();
        for &idx in &seen_indices {
            let info = &store.variants[idx as usize];
            writer.write_all(chrom_bytes)?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(read_start).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(read_end).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(read_name_bytes)?;
            writer.write_all(mate_suffix)?;
            writer.write_all(int_buf.format(mapq).as_bytes())?;
            writer.write_all(strand_tab)?;
            writer.write_all(info.chrom.as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(info.start).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(info.stop).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(info.ref_allele.as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(info.alt_allele.as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(info.genotype.as_bytes())?;
            writer.write_all(b"\n")?;
        }
    }

    writer.flush()?;

    eprintln!(
        "  Processed {read_count} reads, {reads_with_overlaps} with overlaps, {intersection_count} total intersections"
    );

    Ok(intersection_count)
}

/// Combined function: build store and intersect in one call
///
/// This is the main entry point from Python.
///
/// # Arguments
/// * `bam_path` - Path to sorted, indexed BAM file
/// * `bed_path` - Path to variant BED file
/// * `out_path` - Output path for intersections
///
/// # Returns
/// Number of intersections found
pub fn intersect_bam_with_variants(
    bam_path: &str,
    bed_path: &str,
    out_path: &str,
) -> Result<usize> {
    eprintln!("Building variant store from {bed_path}...");
    let store = build_variant_store(bed_path)?;
    eprintln!(
        "  {} chromosomes, {} total variants",
        store.trees.len(),
        store.variants.len()
    );

    eprintln!("Intersecting reads with variants...");
    let count = intersect_bam_with_store(bam_path, &store, out_path)?;
    eprintln!("  {count} intersections found");

    Ok(count)
}

// ============================================================================
// Multi-Sample Support
// ============================================================================

/// Variant metadata for multi-sample processing
#[derive(Clone, Debug)]
pub struct VariantInfoMulti {
    /// Chromosome name (for output)
    pub chrom: String,
    /// Variant start position (0-based)
    pub start: u32,
    /// Variant end position (exclusive)
    pub stop: u32,
    /// Reference allele
    pub ref_allele: String,
    /// Alternate allele
    pub alt_allele: String,
    /// Per-sample genotypes (e.g., ["A|G", "A|A", "G|T"])
    pub sample_genotypes: Vec<String>,
}

/// Multi-sample variant store
pub struct VariantStoreMulti {
    pub variants: Vec<VariantInfoMulti>,
    pub trees: ChromTrees,
    pub num_samples: usize,
}

/// Build multi-sample variant store from BED file
///
/// # BED Format Expected (multi-sample)
/// ```text
/// chrom  start  stop  ref  alt  GT_S1  GT_S2  GT_S3  ...
/// chr10  87400  87401  C   T    C|T    C|C    T|T
/// ```
pub fn build_variant_store_multi(bed_path: &str, num_samples: usize) -> Result<VariantStoreMulti> {
    let file = File::open(bed_path).context("Failed to open BED file")?;
    let mut reader = BufReader::with_capacity(1024 * 1024, file);

    let mut variants: Vec<VariantInfoMulti> = Vec::new();
    let mut chrom_intervals: FxHashMap<String, Vec<IntervalNode<u32, u32>>> = FxHashMap::default();
    let mut line = String::with_capacity(256 + num_samples * 6);

    while reader.read_line(&mut line)? > 0 {
        let trimmed = line.strip_suffix('\n').unwrap_or(&line);
        let trimmed = trimmed.strip_suffix('\r').unwrap_or(trimmed);

        if trimmed.starts_with('#') || trimmed.trim().is_empty() {
            line.clear();
            continue;
        }

        let mut fields = trimmed.split('\t');
        let (Some(chrom_str), Some(start_s), Some(stop_s), Some(ref_s), Some(alt_s)) = (
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
            fields.next(),
        ) else {
            line.clear();
            continue;
        };

        // Collect sample genotypes (skip line if fewer than num_samples genotype columns)
        let mut sample_genotypes = Vec::with_capacity(num_samples);
        for gt in fields.take(num_samples) {
            sample_genotypes.push(gt.to_string());
        }
        if sample_genotypes.len() < num_samples {
            line.clear();
            continue;
        }

        let start = start_s.parse::<u32>().context("Failed to parse start")?;
        let stop = stop_s.parse::<u32>().context("Failed to parse stop")?;

        let idx = variants.len() as u32;
        variants.push(VariantInfoMulti {
            chrom: chrom_str.to_string(),
            start,
            stop,
            ref_allele: ref_s.to_string(),
            alt_allele: alt_s.to_string(),
            sample_genotypes,
        });

        let node = IntervalNode::new(start as i32, (stop - 1) as i32, idx);
        if let Some(nodes) = chrom_intervals.get_mut(chrom_str) {
            nodes.push(node);
        } else {
            chrom_intervals.insert(chrom_str.to_string(), vec![node]);
        }
        line.clear();
    }

    eprintln!(
        "  Parsed {} multi-sample variants ({} samples)",
        variants.len(),
        num_samples
    );

    // Build trees in parallel
    let chrom_list: Vec<_> = chrom_intervals.into_iter().collect();
    let trees_vec: Vec<_> = chrom_list
        .into_par_iter()
        .map(|(chrom, intervals)| {
            let tree = COITree::new(&intervals);
            (chrom, tree)
        })
        .collect();

    let trees: ChromTrees = trees_vec.into_iter().collect();

    Ok(VariantStoreMulti {
        variants,
        trees,
        num_samples,
    })
}

/// Intersect BAM with multi-sample variant store
///
/// Output format includes all sample genotypes:
/// ```text
/// chrom  start  end  read/mate  mapq  strand  vcf_chrom  vcf_start  vcf_end  ref  alt  GT_S1  GT_S2  ...
/// ```
pub fn intersect_bam_with_store_multi(
    bam_path: &str,
    store: &VariantStoreMulti,
    out_path: &str,
) -> Result<usize> {
    let mut bam = bam::Reader::from_path(bam_path).context("Failed to open BAM")?;

    let num_threads = rayon::current_num_threads();
    bam.set_threads(num_threads).ok();

    let header = bam.header().clone();

    let out_file = File::create(out_path)?;
    let mut writer = BufWriter::with_capacity(1024 * 1024, out_file);

    let mut intersection_count = 0;
    let mut read_count = 0;

    // Build chromosome name lookup and direct tid-indexed querent/tree table (O(1) per read).
    let target_count = header.target_count() as usize;
    let mut tid_to_name: Vec<String> = Vec::with_capacity(target_count);
    let mut tid_querents: Vec<Option<(COITreeSortedQuerent<u32, u32>, &VariantTree)>> =
        Vec::with_capacity(target_count);
    for tid in 0..header.target_count() {
        let name = std::str::from_utf8(header.tid2name(tid))
            .unwrap_or("unknown")
            .to_string();
        let entry = store
            .trees
            .get(&name)
            .map(|tree| (SortedQuerent::new(tree), tree));
        tid_to_name.push(name);
        tid_querents.push(entry);
    }

    // Use read() with pre-allocated Record instead of records() iterator for better performance
    let mut read = bam::Record::new();
    let mut seen_indices: smallvec::SmallVec<[u32; 8]> = smallvec::SmallVec::new();
    let mut int_buf = itoa::Buffer::new();
    while let Some(result) = bam.read(&mut read) {
        result?;
        read_count += 1;

        if read.is_unmapped() || read.is_secondary() || read.is_supplementary() {
            continue;
        }
        if read.is_paired() && (read.is_first_in_template() == read.is_last_in_template()) {
            continue;
        }

        let tid = read.tid();
        if tid < 0 || tid as usize >= tid_querents.len() {
            continue;
        }
        let tid_idx = tid as usize;
        let (querent, tree) = match tid_querents[tid_idx].as_mut() {
            Some(entry) => entry,
            None => continue,
        };

        let blocks = crate::cigar_utils::exon_ref_blocks(&read);
        if blocks.is_empty() {
            continue;
        }

        seen_indices.clear();
        let (b0_start, b0_end) = blocks[0];
        querent.query(b0_start, b0_end, |node| {
            let idx = interval_index(node);
            if !seen_indices.contains(&idx) {
                seen_indices.push(idx);
            }
        });
        if blocks.len() > 1 {
            for &(bk_start, bk_end) in &blocks[1..] {
                tree.query(bk_start, bk_end, |node| {
                    let idx = interval_index(node);
                    if !seen_indices.contains(&idx) {
                        seen_indices.push(idx);
                    }
                });
            }
        }

        if seen_indices.is_empty() {
            continue;
        }

        let chrom_bytes = tid_to_name[tid_idx].as_bytes();
        let read_start = read.pos();
        let read_end = read.reference_end();
        let mate_suffix: &[u8] = if !read.is_paired() || read.is_first_in_template() {
            b"/1\t"
        } else {
            b"/2\t"
        };
        let strand_tab: &[u8] = if read.is_reverse() {
            b"\t-\t"
        } else {
            b"\t+\t"
        };
        let mapq = read.mapq();
        let read_name = String::from_utf8_lossy(read.qname());
        let read_name_bytes = read_name.as_bytes();

        intersection_count += seen_indices.len();
        for &idx in &seen_indices {
            let info = &store.variants[idx as usize];
            writer.write_all(chrom_bytes)?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(read_start).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(read_end).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(read_name_bytes)?;
            writer.write_all(mate_suffix)?;
            writer.write_all(int_buf.format(mapq).as_bytes())?;
            writer.write_all(strand_tab)?;
            writer.write_all(info.chrom.as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(info.start).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(int_buf.format(info.stop).as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(info.ref_allele.as_bytes())?;
            writer.write_all(b"\t")?;
            writer.write_all(info.alt_allele.as_bytes())?;
            for gt in &info.sample_genotypes {
                writer.write_all(b"\t")?;
                writer.write_all(gt.as_bytes())?;
            }
            writer.write_all(b"\n")?;
        }
    }

    writer.flush()?;

    eprintln!(
        "  Processed {} reads, {} intersections ({} samples)",
        read_count, intersection_count, store.num_samples
    );

    Ok(intersection_count)
}

/// Combined multi-sample function: build store and intersect
pub fn intersect_bam_with_variants_multi(
    bam_path: &str,
    bed_path: &str,
    out_path: &str,
    num_samples: usize,
) -> Result<usize> {
    eprintln!("Building multi-sample variant store from {bed_path} ({num_samples} samples)...");
    let store = build_variant_store_multi(bed_path, num_samples)?;
    eprintln!(
        "  {} chromosomes, {} total variants",
        store.trees.len(),
        store.variants.len()
    );

    eprintln!("Intersecting reads with variants (multi-sample)...");
    let count = intersect_bam_with_store_multi(bam_path, &store, out_path)?;
    eprintln!("  {count} intersections found");

    Ok(count)
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write as IoWrite;
    use tempfile::NamedTempFile;

    #[test]
    fn test_build_variant_store() {
        let mut bed = NamedTempFile::new().unwrap();
        writeln!(bed, "chr1\t100\t101\tA\tG\tA|G").unwrap();
        writeln!(bed, "chr1\t200\t201\tC\tT\tC|T").unwrap();
        writeln!(bed, "chr2\t300\t301\tG\tA\tG|A").unwrap();
        bed.flush().unwrap();

        let store = build_variant_store(bed.path().to_str().unwrap()).unwrap();

        assert_eq!(store.variants.len(), 3, "Should have 3 variants");
        assert_eq!(store.trees.len(), 2, "Should have 2 chromosomes");
        assert!(store.trees.contains_key("chr1"), "Should have chr1");
        assert!(store.trees.contains_key("chr2"), "Should have chr2");
    }

    #[test]
    fn test_build_variant_store_with_comments() {
        let mut bed = NamedTempFile::new().unwrap();
        writeln!(bed, "# This is a comment").unwrap();
        writeln!(bed, "chr1\t100\t101\tA\tG\tA|G").unwrap();
        writeln!(bed).unwrap(); // Empty line
        writeln!(bed, "chr1\t200\t201\tC\tT\tC|T").unwrap();
        bed.flush().unwrap();

        let store = build_variant_store(bed.path().to_str().unwrap()).unwrap();

        assert_eq!(store.variants.len(), 2, "Should have 2 variants");
        assert_eq!(store.trees.len(), 1, "Should have 1 chromosome");
        assert!(store.trees.contains_key("chr1"), "Should have chr1");
    }

    #[test]
    fn test_index_based_tree_query() {
        // Build a simple tree with indices
        let variants = [
            VariantInfo {
                chrom: "chr1".to_string(),
                start: 100,
                stop: 101,
                ref_allele: "A".to_string(),
                alt_allele: "G".to_string(),
                genotype: "A|G".to_string(),
            },
            VariantInfo {
                chrom: "chr1".to_string(),
                start: 200,
                stop: 201,
                ref_allele: "C".to_string(),
                alt_allele: "T".to_string(),
                genotype: "C|T".to_string(),
            },
        ];

        let intervals: Vec<IntervalNode<u32, u32>> = vec![
            IntervalNode::new(100, 100, 0u32), // Index 0
            IntervalNode::new(200, 200, 1u32), // Index 1
        ];

        let tree: COITree<u32, u32> = COITree::new(&intervals);

        // Query that should hit first variant
        let mut found_indices: Vec<u32> = Vec::new();
        tree.query(50, 150, |node| {
            found_indices.push(interval_index(node));
        });
        assert_eq!(found_indices.len(), 1);
        assert_eq!(found_indices[0], 0);
        assert_eq!(variants[found_indices[0] as usize].ref_allele, "A");

        // Query that should hit both variants
        found_indices.clear();
        tree.query(50, 250, |node| {
            found_indices.push(interval_index(node));
        });
        assert_eq!(found_indices.len(), 2);

        // Query that should hit nothing
        found_indices.clear();
        tree.query(300, 400, |node| {
            found_indices.push(interval_index(node));
        });
        assert_eq!(found_indices.len(), 0);
    }

    #[test]
    fn test_sorted_querent_with_indices() {
        // Verify SortedQuerent works with u32 indices
        let intervals: Vec<IntervalNode<u32, u32>> = vec![
            IntervalNode::new(100, 100, 0u32),
            IntervalNode::new(200, 200, 1u32),
            IntervalNode::new(300, 300, 2u32),
        ];

        let tree: COITree<u32, u32> = COITree::new(&intervals);
        let mut querent: COITreeSortedQuerent<u32, u32> = SortedQuerent::new(&tree);

        // Sorted queries (simulating sorted BAM)
        let mut count = 0;
        querent.query(50, 150, |_| count += 1);
        assert_eq!(count, 1);

        count = 0;
        querent.query(150, 250, |_| count += 1);
        assert_eq!(count, 1);

        count = 0;
        querent.query(250, 350, |_| count += 1);
        assert_eq!(count, 1);
    }
}
