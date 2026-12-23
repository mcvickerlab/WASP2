//! BAM Variant Filter - Fast BAM splitting by variant overlap
//!
//! Replaces Python process_bam() with 4-5x faster Rust implementation.
//! Uses existing coitrees infrastructure from bam_intersect.rs.
//!
//! # Performance
//! - Current Python/samtools: ~450s for 56M reads
//! - Target Rust: ~100s (4-5x faster)
//!
//! # Algorithm
//! 1. Build variant interval tree from BED (reuse bam_intersect)
//! 2. Stream BAM, collect read names overlapping variants
//! 3. Stream BAM again, split to remap/keep based on name membership

use anyhow::{Context, Result};
use coitrees::{COITree, COITreeSortedQuerent, IntervalTree, SortedQuerent};
use rust_htslib::{bam, bam::Read as BamRead};
use rustc_hash::FxHashSet;
use std::time::Instant;

use crate::bam_intersect::{build_variant_store, VariantStore};

// ============================================================================
// Data Structures
// ============================================================================

/// Statistics returned from filtering operation
#[derive(Debug, Clone, Default)]
pub struct FilterStats {
    /// Total reads processed
    pub total_reads: usize,
    /// Reads sent to remap BAM (overlapping variants or their mates)
    pub remap_reads: usize,
    /// Reads sent to keep BAM (no variant overlap)
    pub keep_reads: usize,
    /// Unique read names overlapping variants
    pub unique_remap_names: usize,
    /// Time spent in each phase (ms)
    pub phase1_ms: u64,
    pub phase2_ms: u64,
    pub phase3_ms: u64,
}

/// Configuration for BAM filtering
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct FilterConfig {
    /// Number of threads for BAM reading
    pub read_threads: usize,
    /// Number of threads for BAM writing
    pub write_threads: usize,
    /// Whether input is paired-end
    pub is_paired: bool,
}

impl Default for FilterConfig {
    fn default() -> Self {
        Self {
            read_threads: 4,
            write_threads: 4,
            is_paired: true,
        }
    }
}

// ============================================================================
// Helper Functions
// ============================================================================

/// Build chromosome name lookup from BAM header
fn build_tid_lookup(header: &bam::HeaderView) -> Vec<String> {
    (0..header.target_count())
        .map(|tid| {
            std::str::from_utf8(header.tid2name(tid))
                .unwrap_or("unknown")
                .to_string()
        })
        .collect()
}

// ============================================================================
// Core Algorithm
// ============================================================================

/// Phase 2: Stream BAM, find reads overlapping variants, collect their names
///
/// # Key optimizations
/// - Parallel BAM decompression (rust-htslib thread pool)
/// - SortedQuerent for cache-efficient overlap queries on sorted BAM
/// - FxHashSet for O(1) membership (vs Python set)
fn phase2_collect_remap_names(
    bam_path: &str,
    store: &VariantStore,
    config: &FilterConfig,
) -> Result<FxHashSet<Vec<u8>>> {
    let mut bam = bam::Reader::from_path(bam_path).context("Failed to open BAM for phase 2")?;

    // Enable multi-threaded BAM decompression (use all available threads)
    let num_threads = config.read_threads.min(rayon::current_num_threads());
    bam.set_threads(num_threads).ok();

    let header = bam.header().clone();
    let tid_to_name = build_tid_lookup(&header);

    // Reserve moderate initial capacity so small/medium BAMs stay cache-resident
    // while large BAMs still grow in amortized O(1).
    let mut remap_names: FxHashSet<Vec<u8>> = FxHashSet::default();
    remap_names.reserve(65_536);

    // Direct tid-indexed SortedQuerent + tree references avoid per-read String hashing.
    let mut tid_querents: Vec<Option<(COITreeSortedQuerent<u32, u32>, &COITree<u32, u32>)>> =
        tid_to_name
            .iter()
            .map(|chrom| store.trees.get(chrom).map(|t| (SortedQuerent::new(t), t)))
            .collect();

    let mut processed = 0usize;
    let mut overlapping = 0usize;

    // Use read() with pre-allocated Record instead of records() iterator for better performance
    let mut read = bam::Record::new();
    while let Some(result) = bam.read(&mut read) {
        result?;
        processed += 1;

        if read.is_unmapped() || read.is_secondary() || read.is_supplementary() {
            continue;
        }

        let tid = read.tid();
        if tid < 0 {
            continue;
        }
        let Some(Some((querent, tree))) = tid_querents.get_mut(tid as usize) else {
            continue;
        };

        // Query contiguous non-RefSkip (non-'N') exon blocks directly from raw_cigar()
        // without allocating a Vec<Cigar> per read. Block 0 uses SortedQuerent (monotonic
        // with coordinate-sorted read.pos()); downstream spliced blocks query COITree
        // directly so SortedQuerent's cursor never jumps ahead of subsequent reads.
        let mut cur_ref: i64 = read.pos();
        if cur_ref < 0 {
            continue;
        }
        let mut block_start: Option<i64> = None;
        let mut queried_first_block = false;
        let mut has_overlap = false;

        for &raw in read.raw_cigar() {
            let op = raw & 0xF;
            let len = (raw >> 4) as i64;
            match op {
                // M (0), D (2), = (7), X (8): consume reference within current exon block.
                0 | 2 | 7 | 8 => {
                    if len > 0 {
                        if block_start.is_none() {
                            block_start = Some(cur_ref);
                        }
                        cur_ref += len;
                    }
                }
                // N (3, RefSkip): close current exon block and skip intron.
                3 => {
                    if let Some(bs) = block_start.take() {
                        if cur_ref > bs {
                            let s = bs as i32;
                            let e = (cur_ref - 1) as i32;
                            if !queried_first_block {
                                queried_first_block = true;
                                querent.query(s, e, |_| {
                                    has_overlap = true;
                                });
                            } else {
                                tree.query(s, e, |_| {
                                    has_overlap = true;
                                });
                            }
                            if has_overlap {
                                break;
                            }
                        }
                    }
                    cur_ref += len;
                }
                // I (1), S (4), H (5), P (6): consume 0 reference bases.
                _ => {}
            }
        }

        if !has_overlap {
            if let Some(bs) = block_start {
                if cur_ref > bs {
                    let s = bs as i32;
                    let e = (cur_ref - 1) as i32;
                    if !queried_first_block {
                        querent.query(s, e, |_| {
                            has_overlap = true;
                        });
                    } else {
                        tree.query(s, e, |_| {
                            has_overlap = true;
                        });
                    }
                }
            }
        }

        if has_overlap {
            // Store read name (as bytes, no String allocation)
            remap_names.insert(read.qname().to_vec());
            overlapping += 1;
        }
    }

    eprintln!(
        "  Phase 2: {} reads processed, {} overlapping, {} unique names",
        processed,
        overlapping,
        remap_names.len()
    );

    Ok(remap_names)
}

/// Phase 3: Stream BAM, split to remap/keep based on read name membership
///
/// # Key optimizations
/// - Single pass through BAM
/// - FxHashSet O(1) membership check
/// - Parallel BGZF compression for both output files
fn phase3_split_bam(
    bam_path: &str,
    remap_names: &FxHashSet<Vec<u8>>,
    remap_bam_path: &str,
    keep_bam_path: &str,
    config: &FilterConfig,
) -> Result<(usize, usize)> {
    let mut bam = bam::Reader::from_path(bam_path).context("Failed to open BAM for phase 3")?;

    // Enable multi-threaded BAM reading (use all available threads)
    bam.set_threads(config.read_threads.min(rayon::current_num_threads()))
        .ok();

    // Convert HeaderView to Header for writer
    let header = bam::Header::from_template(bam.header());

    // Create writers with parallel compression (use all available threads, fastest compression)
    let mut remap_writer = bam::Writer::from_path(remap_bam_path, &header, bam::Format::Bam)
        .context("Failed to create remap BAM writer")?;
    remap_writer
        .set_threads(config.write_threads.min(rayon::current_num_threads()))
        .ok();
    remap_writer
        .set_compression_level(bam::CompressionLevel::Fastest)
        .ok();

    let mut keep_writer = bam::Writer::from_path(keep_bam_path, &header, bam::Format::Bam)
        .context("Failed to create keep BAM writer")?;
    keep_writer
        .set_threads(config.write_threads.min(rayon::current_num_threads()))
        .ok();
    keep_writer
        .set_compression_level(bam::CompressionLevel::Fastest)
        .ok();

    let mut remap_count = 0usize;
    let mut keep_count = 0usize;

    // Use read() with pre-allocated Record instead of records() iterator for better performance
    let mut record = bam::Record::new();
    while let Some(result) = bam.read(&mut record) {
        result?;

        if !config.is_paired
            && (record.is_unmapped() || record.is_secondary() || record.is_supplementary())
        {
            continue;
        }

        // For paired-end: if THIS read's name is in the set, BOTH mates go to remap
        // This ensures pairs stay together
        if remap_names.contains(record.qname()) {
            remap_writer.write(&record)?;
            remap_count += 1;
        } else {
            keep_writer.write(&record)?;
            keep_count += 1;
        }
    }

    eprintln!(
        "  Phase 3: {} remap, {} keep ({} total)",
        remap_count,
        keep_count,
        remap_count + keep_count
    );

    Ok((remap_count, keep_count))
}

/// Filter BAM by variant overlap - main entry point
///
/// Replaces process_bam() from intersect_variant_data.py
///
/// # Arguments
/// * `bam_path` - Input BAM file (should be coordinate-sorted)
/// * `bed_path` - Variant BED file (from vcf_to_bed)
/// * `remap_bam_path` - Output BAM for reads needing remapping
/// * `keep_bam_path` - Output BAM for reads not needing remapping
/// * `is_paired` - Whether reads are paired-end
/// * `threads` - Number of threads to use
///
/// # Returns
/// Tuple of (remap_count, keep_count, unique_names)
pub fn filter_bam_by_variants(
    bam_path: &str,
    bed_path: &str,
    remap_bam_path: &str,
    keep_bam_path: &str,
    is_paired: bool,
    threads: usize,
) -> Result<FilterStats> {
    let config = FilterConfig {
        read_threads: threads,
        write_threads: threads,
        is_paired,
    };

    let mut stats = FilterStats::default();

    // Phase 1: Build variant store (reuse from bam_intersect)
    let t0 = Instant::now();
    eprintln!("Phase 1: Building variant store from {bed_path}...");
    let store = build_variant_store(bed_path)?;
    stats.phase1_ms = t0.elapsed().as_millis() as u64;
    eprintln!(
        "  {} chromosomes, {} variants ({}ms)",
        store.trees.len(),
        store.variants.len(),
        stats.phase1_ms
    );

    // Phase 2: Collect overlapping read names
    let t1 = Instant::now();
    eprintln!("Phase 2: Collecting overlapping read names...");
    let remap_names = phase2_collect_remap_names(bam_path, &store, &config)?;
    stats.phase2_ms = t1.elapsed().as_millis() as u64;
    stats.unique_remap_names = remap_names.len();
    eprintln!(
        "  {} unique read names to remap ({}ms)",
        remap_names.len(),
        stats.phase2_ms
    );

    // Phase 3: Split BAM
    let t2 = Instant::now();
    eprintln!("Phase 3: Splitting BAM into remap/keep...");
    let (remap_count, keep_count) = phase3_split_bam(
        bam_path,
        &remap_names,
        remap_bam_path,
        keep_bam_path,
        &config,
    )?;
    stats.phase3_ms = t2.elapsed().as_millis() as u64;
    stats.remap_reads = remap_count;
    stats.keep_reads = keep_count;
    stats.total_reads = remap_count + keep_count;

    let total_ms = stats.phase1_ms + stats.phase2_ms + stats.phase3_ms;
    eprintln!(
        "✅ Filter complete: {} remap, {} keep, {} unique names",
        remap_count,
        keep_count,
        remap_names.len()
    );
    eprintln!(
        "   Total time: {}ms (phase1: {}ms, phase2: {}ms, phase3: {}ms)",
        total_ms, stats.phase1_ms, stats.phase2_ms, stats.phase3_ms
    );

    Ok(stats)
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_build_tid_lookup() {
        // This would need a real BAM file to test properly
        // For now, just verify the function signature works
    }

    #[test]
    fn test_filter_config_default() {
        let config = FilterConfig::default();
        assert_eq!(config.read_threads, 4);
        assert_eq!(config.write_threads, 4);
        assert!(config.is_paired);
    }

    #[test]
    fn test_filter_stats_default() {
        let stats = FilterStats::default();
        assert_eq!(stats.total_reads, 0);
        assert_eq!(stats.remap_reads, 0);
        assert_eq!(stats.keep_reads, 0);
        assert_eq!(stats.unique_remap_names, 0);
    }

    #[test]
    fn test_filter_bam_by_variants_raw_cigar_matches_spliced_exon_blocks() {
        use rust_htslib::bam::{
            record::{Cigar, CigarString},
            Read as _,
        };
        use std::io::Write;

        let dir = tempfile::tempdir().unwrap();
        let mut header = bam::Header::new();
        for ch in ["chr1", "chr2"] {
            header.push_record(
                bam::header::HeaderRecord::new(b"SQ")
                    .push_tag(b"SN", ch)
                    .push_tag(b"LN", 10_000),
            );
        }
        let bam_p = dir.path().join("in.bam");
        let bed_p = dir.path().join("vars.bed");
        let remap_p = dir.path().join("remap.bam");
        let keep_p = dir.path().join("keep.bam");

        // Variants at chr1:120 and chr1:720; no variants on chr2
        {
            let mut bf = std::fs::File::create(&bed_p).unwrap();
            writeln!(bf, "chr1\t120\t121\tA\tG\t0|1").unwrap();
            writeln!(bf, "chr1\t720\t721\tC\tT\t0|1").unwrap();
        }
        {
            let mut w = bam::Writer::from_path(&bam_p, &header, bam::Format::Bam).unwrap();
            let make = |qn: &[u8], tid: i32, pos: i64, cigar: CigarString, flag: u16| {
                let qlen: usize = cigar
                    .iter()
                    .map(|op| match op {
                        Cigar::Match(l)
                        | Cigar::Ins(l)
                        | Cigar::SoftClip(l)
                        | Cigar::Equal(l)
                        | Cigar::Diff(l) => *l as usize,
                        _ => 0,
                    })
                    .sum();
                let mut r = bam::Record::new();
                r.set(qn, Some(&cigar), &vec![b'A'; qlen], &vec![30u8; qlen]);
                r.set_tid(tid);
                r.set_pos(pos);
                r.set_flags(flag);
                r
            };
            // 1. Spliced pair whose intron skips chr1:120 (exon1: 50..90, N: 90..200, exon2: 200..240) -> KEEP
            w.write(&make(
                b"intron_skip",
                0,
                50,
                CigarString(vec![
                    Cigar::Match(40),
                    Cigar::RefSkip(110),
                    Cigar::Match(40),
                ]),
                99,
            ))
            .unwrap();
            w.write(&make(
                b"intron_skip",
                0,
                210,
                CigarString(vec![Cigar::Match(40)]),
                147,
            ))
            .unwrap();
            // 2. Spliced read whose SECOND exon hits chr1:720 -> REMAP both mates
            w.write(&make(
                b"second_exon_hit",
                0,
                300,
                CigarString(vec![
                    Cigar::SoftClip(5),
                    Cigar::Match(20),
                    Cigar::RefSkip(380),
                    Cigar::Match(40),
                ]),
                99,
            ))
            .unwrap();
            w.write(&make(
                b"second_exon_hit",
                0,
                800,
                CigarString(vec![Cigar::Match(40)]),
                147,
            ))
            .unwrap();
            // 3. Read on chr2 (no variants) -> KEEP
            w.write(&make(
                b"no_var_chr2",
                1,
                100,
                CigarString(vec![Cigar::Match(50)]),
                99,
            ))
            .unwrap();
        }

        let stats = filter_bam_by_variants(
            bam_p.to_str().unwrap(),
            bed_p.to_str().unwrap(),
            remap_p.to_str().unwrap(),
            keep_p.to_str().unwrap(),
            true,
            1,
        )
        .unwrap();
        assert_eq!(stats.unique_remap_names, 1);
        assert_eq!(stats.remap_reads, 2);
        assert_eq!(stats.keep_reads, 3);

        let mut rr = bam::Reader::from_path(&remap_p).unwrap();
        let remap_qns: Vec<Vec<u8>> = rr.records().map(|r| r.unwrap().qname().to_vec()).collect();
        assert_eq!(
            remap_qns,
            vec![b"second_exon_hit".to_vec(), b"second_exon_hit".to_vec()]
        );

        let mut kr = bam::Reader::from_path(&keep_p).unwrap();
        let keep_qns: Vec<Vec<u8>> = kr.records().map(|r| r.unwrap().qname().to_vec()).collect();
        assert_eq!(
            keep_qns,
            vec![
                b"intron_skip".to_vec(),
                b"intron_skip".to_vec(),
                b"no_var_chr2".to_vec(),
            ]
        );
    }
}
