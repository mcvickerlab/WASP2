//! CIGAR-aware position mapping utilities for INDEL support
//!
#![allow(dead_code)] // Utility functions for future optimization paths
//!
//! This module provides efficient reference-to-query position mapping using
//! rust-htslib's `aligned_pairs_full()` API, which matches pysam's
//! `get_aligned_pairs(matches_only=False)`.
//!
//! # Key Concepts
//!
//! When a read has insertions or deletions in its CIGAR string, the simple
//! arithmetic `query_pos = ref_pos - read_start` is WRONG. We need to account
//! for CIGAR operations that consume reference vs query bases differently.
//!
//! ## CIGAR Operations
//! - M/=/X: consume both ref and query (1:1 mapping)
//! - I: consume query only (insertion in read)
//! - D/N: consume ref only (deletion/skip in read)
//! - S: consume query only (soft clip)
//! - H: consume neither (hard clip)
//!
//! ## Position Mapping for Indels
//!
//! For a deletion in the read (ref bases with no query bases), we need TWO mappings:
//! - `ref2query_left`: maps ref_pos to the LAST query position BEFORE the deletion
//! - `ref2query_right`: maps ref_pos to the FIRST query position AFTER the deletion
//!
//! This allows proper slicing: use left for variant start, right for variant end.
//!
//! # Performance
//!
//! - `aligned_pairs_full()` is O(n) where n = alignment length
//! - Building maps is O(n) with two passes
//! - Single position lookup via `find_query_position()` is O(k) where k = CIGAR ops
//!
//! For reads with few variants, targeted lookup is faster than building full maps.

use anyhow::Result;
use rust_htslib::bam;
use rustc_hash::FxHashMap;

/// BAM CIGAR operation codes (from SAM/BAM specification).
const BAM_CMATCH: u32 = 0;
const BAM_CINS: u32 = 1;
const BAM_CDEL: u32 = 2;
const BAM_CREF_SKIP: u32 = 3;
const BAM_CSOFT_CLIP: u32 = 4;
const BAM_CEQUAL: u32 = 7;
const BAM_CDIFF: u32 = 8;

/// Position mapping result for a reference position
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum QueryPosition {
    /// Exact match: ref position maps to this query position
    Mapped(usize),
    /// Deletion: ref position is deleted, use flanking positions
    Deleted {
        left_flank: usize,
        right_flank: usize,
    },
    /// Not covered: ref position is outside the alignment
    NotCovered,
}

/// Build reference-to-query position mappings directly from the raw BAM CIGAR
/// buffer without allocating an intermediate `Vec<Cigar>` or `aligned_pairs_full` vector.
///
/// This is the Rust equivalent of Python's:
/// ```python
/// pairs = read.get_aligned_pairs(matches_only=False)
/// ```
///
/// # Returns
/// Two HashMaps:
/// - `ref2query_left`: For each ref position, the nearest LEFT query position
/// - `ref2query_right`: For each ref position, the nearest RIGHT query position
///
/// For matched positions, both maps return the same value.
/// For deletions, left gives the position BEFORE, right gives the position AFTER.
///
/// # Performance
/// O(n) where n = alignment length. Builds ~n entries in each map.
/// Consider using `find_query_position()` for single lookups.
pub fn build_ref2query_maps(read: &bam::Record) -> (FxHashMap<i64, usize>, FxHashMap<i64, usize>) {
    let raw_cigar = read.raw_cigar();
    if raw_cigar.is_empty() {
        return (FxHashMap::default(), FxHashMap::default());
    }

    let mut ref_span: usize = 0;
    for &raw in raw_cigar {
        let len = (raw >> 4) as usize;
        match raw & 0b1111 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF | BAM_CDEL | BAM_CREF_SKIP => {
                ref_span += len;
            }
            _ => {}
        }
    }

    let mut ref2query_left: FxHashMap<i64, usize> = FxHashMap::default();
    let mut ref2query_right: FxHashMap<i64, usize> = FxHashMap::default();
    ref2query_left.reserve(ref_span);
    ref2query_right.reserve(ref_span);

    // Forward pass: build left mapping and compute end coordinates.
    let mut query_pos: usize = 0;
    let mut ref_pos: i64 = read.pos();
    let mut last_query_pos: Option<usize> = None;

    for &raw in raw_cigar {
        let len = (raw >> 4) as usize;
        if len == 0 {
            continue;
        }
        match raw & 0b1111 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                for offset in 0..len {
                    ref2query_left.insert(ref_pos + offset as i64, query_pos + offset);
                }
                query_pos += len;
                ref_pos += len as i64;
                last_query_pos = Some(query_pos - 1);
            }
            BAM_CINS | BAM_CSOFT_CLIP => {
                query_pos += len;
                last_query_pos = Some(query_pos - 1);
            }
            BAM_CDEL | BAM_CREF_SKIP => {
                if let Some(lqp) = last_query_pos {
                    for offset in 0..len {
                        ref2query_left.insert(ref_pos + offset as i64, lqp);
                    }
                }
                ref_pos += len as i64;
            }
            _ => {}
        }
    }

    // Backward pass: build right mapping from end coordinates.
    let mut next_query_pos: Option<usize> = None;
    for &raw in raw_cigar.iter().rev() {
        let len = (raw >> 4) as usize;
        if len == 0 {
            continue;
        }
        match raw & 0b1111 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                query_pos -= len;
                ref_pos -= len as i64;
                for offset in 0..len {
                    ref2query_right.insert(ref_pos + offset as i64, query_pos + offset);
                }
                next_query_pos = Some(query_pos);
            }
            BAM_CINS | BAM_CSOFT_CLIP => {
                query_pos -= len;
                next_query_pos = Some(query_pos);
            }
            BAM_CDEL | BAM_CREF_SKIP => {
                ref_pos -= len as i64;
                if let Some(nqp) = next_query_pos {
                    for offset in 0..len {
                        ref2query_right.insert(ref_pos + offset as i64, nqp);
                    }
                }
            }
            _ => {}
        }
    }

    (ref2query_left, ref2query_right)
}

/// Resolve left/right query positions for a slice of reference intervals `(ref_start, ref_end)`
/// directly from `read.raw_cigar()` without building full-read HashMaps.
///
/// For each `(ref_start, ref_end)`, produces `(ref2query_left.get(&ref_start), ref2query_right.get(&(ref_end - 1)))`,
/// matching `build_ref2query_maps` bit-for-bit.
pub(crate) fn resolve_ref_intervals_left_right(
    read: &bam::Record,
    intervals: &[(i64, i64)],
    out: &mut smallvec::SmallVec<[(Option<usize>, Option<usize>); 8]>,
) {
    out.clear();
    out.resize(intervals.len(), (None, None));
    if intervals.is_empty() {
        return;
    }
    let raw_cigar = read.raw_cigar();
    if raw_cigar.is_empty() {
        return;
    }

    // Forward pass: resolve `ref_start` -> left query pos, and track total query/ref end.
    let mut query_pos: usize = 0;
    let mut ref_pos: i64 = read.pos();
    let mut last_query_pos: Option<usize> = None;

    for &raw in raw_cigar {
        let len = (raw >> 4) as usize;
        if len == 0 {
            continue;
        }
        match raw & 0b1111 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                let end = ref_pos + len as i64;
                for (slot, &(ref_start, _)) in out.iter_mut().zip(intervals.iter()) {
                    if slot.0.is_none() && ref_start >= ref_pos && ref_start < end {
                        slot.0 = Some(query_pos + (ref_start - ref_pos) as usize);
                    }
                }
                query_pos += len;
                ref_pos = end;
                last_query_pos = Some(query_pos - 1);
            }
            BAM_CINS | BAM_CSOFT_CLIP => {
                query_pos += len;
                last_query_pos = Some(query_pos - 1);
            }
            BAM_CDEL | BAM_CREF_SKIP => {
                let end = ref_pos + len as i64;
                if let Some(lqp) = last_query_pos {
                    for (slot, &(ref_start, _)) in out.iter_mut().zip(intervals.iter()) {
                        if slot.0.is_none() && ref_start >= ref_pos && ref_start < end {
                            slot.0 = Some(lqp);
                        }
                    }
                }
                ref_pos = end;
            }
            _ => {}
        }
    }

    // Backward pass: resolve `ref_end - 1` -> right query pos.
    let mut next_query_pos: Option<usize> = None;
    for &raw in raw_cigar.iter().rev() {
        let len = (raw >> 4) as usize;
        if len == 0 {
            continue;
        }
        match raw & 0b1111 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                let end = ref_pos;
                query_pos -= len;
                ref_pos -= len as i64;
                for (slot, &(_, ref_end)) in out.iter_mut().zip(intervals.iter()) {
                    let target = ref_end - 1;
                    if slot.1.is_none() && target >= ref_pos && target < end {
                        slot.1 = Some(query_pos + (target - ref_pos) as usize);
                    }
                }
                next_query_pos = Some(query_pos);
            }
            BAM_CINS | BAM_CSOFT_CLIP => {
                query_pos -= len;
                next_query_pos = Some(query_pos);
            }
            BAM_CDEL | BAM_CREF_SKIP => {
                let end = ref_pos;
                ref_pos -= len as i64;
                if let Some(nqp) = next_query_pos {
                    for (slot, &(_, ref_end)) in out.iter_mut().zip(intervals.iter()) {
                        let target = ref_end - 1;
                        if slot.1.is_none() && target >= ref_pos && target < end {
                            slot.1 = Some(nqp);
                        }
                    }
                }
            }
            _ => {}
        }
    }
}

/// Find query position for a single reference position by walking raw CIGAR ops
///
/// This is more efficient than building full maps when you only need 1-4 lookups.
///
/// # Arguments
/// * `read` - BAM record
/// * `target_ref_pos` - Reference position to find (0-based)
///
/// # Returns
/// - `Some(query_pos)` if the position is mapped
/// - `None` if the position is in a deletion or outside alignment
///
/// # Performance
/// O(k) where k = number of CIGAR operations (typically <10), zero heap allocation.
#[inline]
pub fn find_query_position(read: &bam::Record, target_ref_pos: i64) -> Option<usize> {
    let mut query_pos: usize = 0;
    let mut ref_pos = read.pos();
    if target_ref_pos < ref_pos {
        return None;
    }

    for &raw in read.raw_cigar() {
        let len = (raw >> 4) as usize;
        match raw & 0b1111 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                let end = ref_pos + len as i64;
                if target_ref_pos < end {
                    return Some(query_pos + (target_ref_pos - ref_pos) as usize);
                }
                query_pos += len;
                ref_pos = end;
            }
            BAM_CINS | BAM_CSOFT_CLIP => {
                query_pos += len;
            }
            BAM_CDEL | BAM_CREF_SKIP => {
                let end = ref_pos + len as i64;
                if target_ref_pos < end {
                    return None;
                }
                ref_pos = end;
            }
            _ => {}
        }
    }

    None
}

/// Find query position with flanking information for deletions
///
/// Enhanced version that returns flanking positions for deleted bases.
///
/// # Returns
/// - `QueryPosition::Mapped(pos)` - exact mapping
/// - `QueryPosition::Deleted { left, right }` - position is deleted, use flanks
/// - `QueryPosition::NotCovered` - position outside alignment
pub fn find_query_position_with_flanks(read: &bam::Record, target_ref_pos: i64) -> QueryPosition {
    let mut query_pos: usize = 0;
    let mut ref_pos = read.pos();
    if target_ref_pos < ref_pos {
        return QueryPosition::NotCovered;
    }
    let mut last_query_pos: usize = 0;

    for &raw in read.raw_cigar() {
        let len = (raw >> 4) as usize;
        match raw & 0b1111 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                let end = ref_pos + len as i64;
                if target_ref_pos < end {
                    let offset = (target_ref_pos - ref_pos) as usize;
                    return QueryPosition::Mapped(query_pos + offset);
                }
                query_pos += len;
                ref_pos = end;
                last_query_pos = query_pos.saturating_sub(1);
            }
            BAM_CINS | BAM_CSOFT_CLIP => {
                query_pos += len;
                last_query_pos = query_pos.saturating_sub(1);
            }
            BAM_CDEL | BAM_CREF_SKIP => {
                let end = ref_pos + len as i64;
                if target_ref_pos < end {
                    return QueryPosition::Deleted {
                        left_flank: last_query_pos,
                        right_flank: query_pos,
                    };
                }
                ref_pos = end;
            }
            _ => {}
        }
    }

    QueryPosition::NotCovered
}

/// Apply allele substitution to a sequence with CIGAR awareness
///
/// This handles:
/// - SNPs: simple base replacement
/// - Deletions: remove bases from sequence
/// - Insertions: add bases to sequence
///
/// # Arguments
/// * `seq` - Original read sequence
/// * `qual` - Original quality scores
/// * `ref_start` - Variant reference start position (0-based)
/// * `ref_end` - Variant reference end position (exclusive, 0-based)
/// * `ref_allele` - Reference allele string
/// * `alt_allele` - Alternate allele to substitute
/// * `ref2query_left` - Left position mapping (for variant start)
/// * `ref2query_right` - Right position mapping (for variant end)
///
/// # Returns
/// (new_sequence, new_quality) with substitution applied
pub fn apply_cigar_aware_substitution(
    seq: &[u8],
    qual: &[u8],
    ref_start: i64,
    ref_end: i64,
    ref_allele: &str,
    alt_allele: &str,
    ref2query_left: &FxHashMap<i64, usize>,
    ref2query_right: &FxHashMap<i64, usize>,
) -> Result<(Vec<u8>, Vec<u8>)> {
    // Get query positions using appropriate mappings
    let query_start = ref2query_left
        .get(&ref_start)
        .copied()
        .ok_or_else(|| anyhow::anyhow!("Ref position {ref_start} not in left map"))?;

    // For end position, we want the position AFTER the last ref base
    // ref_end is exclusive, so we look up ref_end - 1 and add 1
    let query_end = ref2query_right
        .get(&(ref_end - 1))
        .map(|&p| p + 1)
        .ok_or_else(|| anyhow::anyhow!("Ref position {} not in right map", ref_end - 1))?;

    let ref_len = ref_allele.len();
    let alt_len = alt_allele.len();

    // Build new sequence
    let mut new_seq = Vec::with_capacity(seq.len() + alt_len.saturating_sub(ref_len));
    let mut new_qual = Vec::with_capacity(qual.len() + alt_len.saturating_sub(ref_len));

    // Part before variant
    new_seq.extend_from_slice(&seq[..query_start]);
    new_qual.extend_from_slice(&qual[..query_start]);

    // Substitute allele
    new_seq.extend_from_slice(alt_allele.as_bytes());

    // Handle quality scores for the substituted region
    if alt_len == ref_len {
        // Same length: use original qualities
        if query_end <= qual.len() {
            new_qual.extend_from_slice(&qual[query_start..query_end]);
        }
    } else if alt_len < ref_len {
        // Deletion: truncate qualities
        let qual_to_copy = alt_len.min(query_end.saturating_sub(query_start));
        if query_start + qual_to_copy <= qual.len() {
            new_qual.extend_from_slice(&qual[query_start..query_start + qual_to_copy]);
        }
    } else {
        // Insertion: copy original quals + fill extra with default Q30
        let orig_qual_len = query_end
            .saturating_sub(query_start)
            .min(qual.len() - query_start);
        if query_start + orig_qual_len <= qual.len() {
            new_qual.extend_from_slice(&qual[query_start..query_start + orig_qual_len]);
        }
        let extra_needed = alt_len.saturating_sub(orig_qual_len);
        new_qual.extend(std::iter::repeat_n(30u8, extra_needed));
    }

    // Part after variant
    if query_end < seq.len() {
        new_seq.extend_from_slice(&seq[query_end..]);
    }
    if query_end < qual.len() {
        new_qual.extend_from_slice(&qual[query_end..]);
    }

    Ok((new_seq, new_qual))
}

/// Extract contiguous 0-based inclusive `[block_start, block_end]` reference intervals
/// consumed by a read alignment while splitting at `Cigar::RefSkip` (`N`, spliced introns).
///
/// Matches `bedtools intersect -split` exon-block semantics:
/// - `M`, `=`, `X`, and `D` advance reference coordinates within the current exon block.
/// - `I`, `S`, `H`, and `P` consume 0 reference bases without breaking the exon block.
/// - `N` (`Cigar::RefSkip`) closes the current exon block and skips the intron.
#[inline]
pub fn exon_ref_blocks(read: &bam::Record) -> smallvec::SmallVec<[(i32, i32); 4]> {
    let mut blocks: smallvec::SmallVec<[(i32, i32); 4]> = smallvec::SmallVec::new();
    let mut cur_ref: i64 = read.pos();
    if cur_ref < 0 {
        return blocks;
    }
    let mut block_start: Option<i64> = None;

    for &raw in read.raw_cigar() {
        let l = (raw >> 4) as i64;
        match raw & 0b1111 {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF | BAM_CDEL => {
                if l > 0 {
                    if block_start.is_none() {
                        block_start = Some(cur_ref);
                    }
                    cur_ref += l;
                }
            }
            BAM_CREF_SKIP => {
                if let Some(bs) = block_start.take() {
                    if cur_ref > bs {
                        blocks.push((bs as i32, (cur_ref - 1) as i32));
                    }
                }
                cur_ref += l;
            }
            _ => {}
        }
    }

    if let Some(bs) = block_start {
        if cur_ref > bs {
            blocks.push((bs as i32, (cur_ref - 1) as i32));
        }
    }

    blocks
}

/// Check if any variants in a list are indels (different ref/alt lengths)
pub fn has_indels(variants: &[(i64, i64, &str, &str)]) -> bool {
    variants
        .iter()
        .any(|(_, _, ref_allele, alt_allele)| ref_allele.len() != alt_allele.len())
}

/// Segment a sequence based on variant positions
///
/// Returns segments suitable for haplotype generation:
/// - Even indices (0, 2, 4, ...): non-variant regions
/// - Odd indices (1, 3, 5, ...): variant regions to be swapped
///
/// # Arguments
/// * `seq` - Original sequence
/// * `qual` - Original quality scores
/// * `variant_positions` - List of (query_start, query_end) positions
///
/// # Returns
/// (seq_segments, qual_segments) where segments alternate between
/// non-variant and variant regions
pub fn segment_sequence(
    seq: &[u8],
    qual: &[u8],
    variant_positions: &[(usize, usize)],
) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let mut seq_segments = Vec::new();
    let mut qual_segments = Vec::new();
    let mut last_end = 0;

    for &(start, end) in variant_positions {
        // Non-variant segment before this variant
        seq_segments.push(seq[last_end..start].to_vec());
        qual_segments.push(qual[last_end..start].to_vec());

        // Variant segment
        seq_segments.push(seq[start..end].to_vec());
        qual_segments.push(qual[start..end].to_vec());

        last_end = end;
    }

    // Final non-variant segment
    seq_segments.push(seq[last_end..].to_vec());
    qual_segments.push(qual[last_end..].to_vec());

    (seq_segments, qual_segments)
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_query_position_enum() {
        let mapped = QueryPosition::Mapped(42);
        let deleted = QueryPosition::Deleted {
            left_flank: 10,
            right_flank: 11,
        };
        let not_covered = QueryPosition::NotCovered;

        assert_eq!(mapped, QueryPosition::Mapped(42));
        assert_eq!(
            deleted,
            QueryPosition::Deleted {
                left_flank: 10,
                right_flank: 11
            }
        );
        assert_eq!(not_covered, QueryPosition::NotCovered);
    }

    #[test]
    fn test_has_indels_snp_only() {
        let variants = [(100, 101, "A", "G"), (200, 201, "C", "T")];
        let variants_ref: Vec<(i64, i64, &str, &str)> = variants
            .iter()
            .map(|(s, e, r, a)| (*s as i64, *e as i64, *r, *a))
            .collect();
        assert!(!has_indels(&variants_ref));
    }

    #[test]
    fn test_has_indels_with_deletion() {
        let variants = [
            (100, 101, "A", "G"),   // SNP
            (200, 203, "ACG", "A"), // Deletion
        ];
        let variants_ref: Vec<(i64, i64, &str, &str)> = variants
            .iter()
            .map(|(s, e, r, a)| (*s as i64, *e as i64, *r, *a))
            .collect();
        assert!(has_indels(&variants_ref));
    }

    #[test]
    fn test_has_indels_with_insertion() {
        let variants = [
            (100, 101, "A", "ACGT"), // Insertion
        ];
        let variants_ref: Vec<(i64, i64, &str, &str)> = variants
            .iter()
            .map(|(s, e, r, a)| (*s as i64, *e as i64, *r, *a))
            .collect();
        assert!(has_indels(&variants_ref));
    }

    #[test]
    fn test_segment_sequence() {
        let seq = b"AAAAABBBBBCCCCC";
        let qual = vec![30u8; 15];
        let positions = vec![(5, 10)]; // Variant at positions 5-10

        let (seq_segs, qual_segs) = segment_sequence(seq, &qual, &positions);

        assert_eq!(seq_segs.len(), 3); // before, variant, after
        assert_eq!(seq_segs[0], b"AAAAA"); // before
        assert_eq!(seq_segs[1], b"BBBBB"); // variant
        assert_eq!(seq_segs[2], b"CCCCC"); // after

        assert_eq!(qual_segs.len(), 3);
        assert_eq!(qual_segs[0].len(), 5);
        assert_eq!(qual_segs[1].len(), 5);
        assert_eq!(qual_segs[2].len(), 5);
    }

    #[test]
    fn test_segment_sequence_multiple_variants() {
        let seq = b"AAABBBCCCDDDEEE";
        let qual = vec![30u8; 15];
        let positions = vec![(3, 6), (9, 12)]; // Two variants

        let (seq_segs, _qual_segs) = segment_sequence(seq, &qual, &positions);

        assert_eq!(seq_segs.len(), 5); // before, var1, between, var2, after
        assert_eq!(seq_segs[0], b"AAA");
        assert_eq!(seq_segs[1], b"BBB");
        assert_eq!(seq_segs[2], b"CCC");
        assert_eq!(seq_segs[3], b"DDD");
        assert_eq!(seq_segs[4], b"EEE");
    }

    #[test]
    fn test_raw_cigar_maps_and_resolvers_match_aligned_pairs_full() {
        use rust_htslib::bam::{
            ext::BamRecordExtensions,
            record::{Cigar, CigarString},
        };

        let cases: Vec<(i64, Vec<Cigar>)> = vec![
            (100, vec![Cigar::Match(20)]),
            (
                100,
                vec![
                    Cigar::HardClip(4),
                    Cigar::SoftClip(3),
                    Cigar::Match(5),
                    Cigar::Ins(2),
                    Cigar::Equal(4),
                    Cigar::Del(3),
                    Cigar::Diff(4),
                    Cigar::RefSkip(25),
                    Cigar::Match(5),
                    Cigar::SoftClip(2),
                ],
            ),
            (50, vec![Cigar::Del(3), Cigar::Match(6)]),
            (50, vec![Cigar::Match(6), Cigar::Del(3)]),
            (50, vec![Cigar::Match(5), Cigar::Del(2), Cigar::Ins(3)]),
            (50, vec![Cigar::SoftClip(3), Cigar::Del(2), Cigar::Match(5)]),
        ];

        for (pos, ops) in cases {
            let qlen: usize = ops
                .iter()
                .map(|op| match *op {
                    Cigar::Match(l)
                    | Cigar::Ins(l)
                    | Cigar::SoftClip(l)
                    | Cigar::Equal(l)
                    | Cigar::Diff(l) => l as usize,
                    _ => 0,
                })
                .sum();
            let seq = vec![b'A'; qlen];
            let qual = vec![30u8; qlen];
            let mut rec = bam::Record::new();
            rec.set(b"r1", Some(&CigarString(ops)), &seq, &qual);
            rec.set_pos(pos);

            // Reference oracle using rust_htslib::aligned_pairs_full()
            let pairs: Vec<[Option<i64>; 2]> = rec.aligned_pairs_full().collect();
            let mut oracle_left: FxHashMap<i64, usize> = FxHashMap::default();
            let mut oracle_right: FxHashMap<i64, usize> = FxHashMap::default();
            let mut last_q: Option<usize> = None;
            for p in &pairs {
                match (p[0], p[1]) {
                    (Some(q), Some(r)) => {
                        oracle_left.insert(r, q as usize);
                        last_q = Some(q as usize);
                    }
                    (None, Some(r)) => {
                        if let Some(lq) = last_q {
                            oracle_left.insert(r, lq);
                        }
                    }
                    (Some(q), None) => last_q = Some(q as usize),
                    (None, None) => {}
                }
            }
            let mut next_q: Option<usize> = None;
            for p in pairs.iter().rev() {
                match (p[0], p[1]) {
                    (Some(q), Some(r)) => {
                        oracle_right.insert(r, q as usize);
                        next_q = Some(q as usize);
                    }
                    (None, Some(r)) => {
                        if let Some(nq) = next_q {
                            oracle_right.insert(r, nq);
                        }
                    }
                    (Some(q), None) => next_q = Some(q as usize),
                    (None, None) => {}
                }
            }

            let (got_left, got_right) = build_ref2query_maps(&rec);
            assert_eq!(got_left, oracle_left);
            assert_eq!(got_right, oracle_right);

            // Test resolve_ref_intervals_left_right and find_query_position across full span
            let end_ref = rec.reference_end() + 2;
            let intervals: Vec<(i64, i64)> = (pos - 2..end_ref).map(|p| (p, p + 1)).collect();
            let mut resolved = smallvec::SmallVec::new();
            resolve_ref_intervals_left_right(&rec, &intervals, &mut resolved);
            for (&(rs, re), &(gl, gr)) in intervals.iter().zip(resolved.iter()) {
                assert_eq!(gl, oracle_left.get(&rs).copied());
                assert_eq!(gr, oracle_right.get(&(re - 1)).copied());
            }

            let exact_oracle: FxHashMap<i64, usize> = pairs
                .iter()
                .filter_map(|p| match (p[0], p[1]) {
                    (Some(q), Some(r)) => Some((r, q as usize)),
                    _ => None,
                })
                .collect();
            for rp in pos - 2..end_ref {
                assert_eq!(
                    find_query_position(&rec, rp),
                    exact_oracle.get(&rp).copied()
                );
            }
        }
    }
}
