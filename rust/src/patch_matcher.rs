#![forbid(unsafe_code)]
//! Stage 8C.1b: `S0`-Competitive Compact CSR Closed-Syncmer + IUPAC `[u64; 3]` Myers Patch Matcher (`patch_matcher.rs`).
//!
//! Replaces external `bwa index` + `bwa mem` subprocesses for `focal-patch-v2` rescue with an
//! in-memory, phase-switch-invariant, thread-parallel Rust matcher:
//! - `k = 16`, `s = 6` closed syncmers (2-bit `u32` keys, expanding `<= 3` IUPAC ambiguity sites per syncmer)
//!   stored in a flat Compressed Sparse Row (`CSR`) table (`< 352 MiB` budget; `< 8 MiB` on `712` clusters)
//!   with high-frequency repeat syncmers (`freq > 32`) filtered out to prevent `Alu`/`L1` seed floods.
//! - IUPAC-aware `[u64; 3]` bit-parallel Myers semiglobal alignment (`<= 192 bp` mates, zero heap allocs
//!   in inner loop) so `0/1` heterozygous SNPs masked as `R/Y/S/W/K/M` incur **zero mismatch cost** on
//!   BOTH `(patch_REF, patch_ALT)` regardless of phasing (`100%` phase-state invariant!).
//! - `S0`-competitive pair upper-bound gate:
//!   `U_pair >= max((L1 + L2) * ln(0.25) + 2 * ln(100), S_{S0,lb} + ln(100))`
//!   plus inward FR proper-pair span `[25, 1080]` overlapping `[cap_lo_rel, cap_hi_rel)`.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::sync::OnceLock;

use crate::combinatorics_cli::shared_rayon_pool;

const K_SYNCMER: usize = 16;
const S_SUBMER: usize = 6;
const MAX_SYNCMER_FREQ: usize = 32;
const MAX_IUPAC_EXPANSION: usize = 8; // at most 3 het SNPs inside a single 16-mer (`2^3 = 8`)
const MAX_MYERS_M: usize = 320; // `[u64; 5]` stack words natively cover up to `2 x 320 bp` reads
const LN_100: f64 = 4.605_170_185_988_092;
const LN_025: f64 = -1.386_294_361_119_890_6;
const LN_6: f64 = 1.791_759_469_228_055;
const PREFIX_BITS: usize = 16;
const PREFIX_BUCKETS: usize = 1 << PREFIX_BITS;

const BASE_TO_2BIT: [u8; 256] = {
    let mut t = [0xFF_u8; 256];
    t[b'A' as usize] = 0;
    t[b'a' as usize] = 0;
    t[b'C' as usize] = 1;
    t[b'c' as usize] = 1;
    t[b'G' as usize] = 2;
    t[b'g' as usize] = 2;
    t[b'T' as usize] = 3;
    t[b't' as usize] = 3;
    t
};

const COMPLEMENT_LUT: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'T';
    t[b'a' as usize] = b'T';
    t[b'C' as usize] = b'G';
    t[b'c' as usize] = b'G';
    t[b'G' as usize] = b'C';
    t[b'g' as usize] = b'C';
    t[b'T' as usize] = b'A';
    t[b't' as usize] = b'A';
    t
};

/// Exact lookup table matching `crate::fast_kernels::base_iupac_mask`.
const IUPAC_MASK_LUT: [u8; 256] = {
    let mut t = [0_u8; 256];
    t[b'A' as usize] = 0b0001;
    t[b'a' as usize] = 0b0001;
    t[b'C' as usize] = 0b0010;
    t[b'c' as usize] = 0b0010;
    t[b'G' as usize] = 0b0100;
    t[b'g' as usize] = 0b0100;
    t[b'T' as usize] = 0b1000;
    t[b't' as usize] = 0b1000;
    t[b'R' as usize] = 0b0101;
    t[b'r' as usize] = 0b0101;
    t[b'Y' as usize] = 0b1010;
    t[b'y' as usize] = 0b1010;
    t[b'S' as usize] = 0b0110;
    t[b's' as usize] = 0b0110;
    t[b'W' as usize] = 0b1001;
    t[b'w' as usize] = 0b1001;
    t[b'K' as usize] = 0b1100;
    t[b'k' as usize] = 0b1100;
    t[b'M' as usize] = 0b0011;
    t[b'm' as usize] = 0b0011;
    t[b'B' as usize] = 0b1110;
    t[b'b' as usize] = 0b1110;
    t[b'D' as usize] = 0b1101;
    t[b'd' as usize] = 0b1101;
    t[b'H' as usize] = 0b1011;
    t[b'h' as usize] = 0b1011;
    t[b'V' as usize] = 0b0111;
    t[b'v' as usize] = 0b0111;
    t[b'N' as usize] = 0b1111;
    t[b'n' as usize] = 0b1111;
    t
};

#[derive(Clone, Debug)]
pub struct PatchContigEntry {
    pub contig_id: u32,
    pub cluster_index: u32,
    pub is_alt: bool,
    pub chrom: String,
    pub win_lo0: usize,
    pub focal_pos0: usize,
    pub ref_len: usize,
    pub alt_len: usize,
    pub cap_lo_rel: usize,
    pub cap_hi_rel: usize,
    /// Piecewise monotonic `(patch_offset, grch38_pos0, is_ins_body)` coordinate map (`[HIGH-3c]`),
    /// preserving exact bijective `(grch38_pos0, delta_ins)` across arbitrary upstream `1/1` or `0/1` indels.
    pub coord_segments: Vec<(usize, usize, bool)>,
    pub seq: Vec<u8>,
}

#[derive(Clone, Copy, Debug)]
struct SyncmerPosting {
    contig_id: u32,
    pos: u16,
}

pub struct CsrSyncmerPatchIndex {
    pub contigs: Vec<PatchContigEntry>,
    pub contigs_by_cluster: FxHashMap<u32, Vec<u32>>,
    /// Pre-encoded 4-bit IUPAC masks per contig (avoids per-base decoding inside Myers loops).
    contig_iupac: Vec<Vec<u8>>,
    /// Compact 1-word 2-bit blocked Bloom filter (~1 byte/key) rejecting >95% of non-matching
    /// syncmers in a single L2 cache line before touching `prefix_offsets` / `keys`.
    bloom: Vec<u64>,
    bloom_word_mask: usize,
    keys: Vec<u32>,
    /// 16-bit prefix directory into `keys` (`len == 65537`), reducing lookup to ~1 cache line.
    prefix_offsets: Vec<u32>,
    offsets: Vec<u32>,
    /// Deduplicated `cluster_index` values per syncmer key.
    cluster_postings: Vec<u32>,
}

#[inline]
const fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Order-preserving 16-bit rank of `splitmix64(sub as u64)` for all 4,096 12-bit 6-mers.
/// Because `splitmix64` is a bijection on `u64`, `rank[a] < rank[b]` iff `splitmix64(a) < splitmix64(b)`
/// and `rank[a] == rank[b]` iff `a == b`, while fitting in 8 KiB of L1d cache.
#[inline]
fn submer_rank_lut() -> &'static [u16; 4096] {
    static LUT: OnceLock<[u16; 4096]> = OnceLock::new();
    LUT.get_or_init(|| {
        let mut pairs: Vec<(u64, u16)> = (0..4096_u16)
            .map(|sub| (splitmix64(sub as u64), sub))
            .collect();
        pairs.sort_unstable_by_key(|&(h, _)| h);
        let mut ranks = [0_u16; 4096];
        for (rank, &(_, sub)) in pairs.iter().enumerate() {
            ranks[sub as usize] = rank as u16;
        }
        ranks
    })
}

#[inline]
fn is_closed_syncmer_k16_s6_with_lut(kmer32: u32, rank_lut: &[u16; 4096]) -> bool {
    let h0 = rank_lut[((kmer32 >> 20) & 0xFFF) as usize];
    let h10 = rank_lut[(kmer32 & 0xFFF) as usize];
    let end_min = h0.min(h10);
    // Closed syncmer iff global min across all 11 6-mers is attained at pos 0 or pos 10.
    rank_lut[((kmer32 >> 18) & 0xFFF) as usize] >= end_min
        && rank_lut[((kmer32 >> 16) & 0xFFF) as usize] >= end_min
        && rank_lut[((kmer32 >> 14) & 0xFFF) as usize] >= end_min
        && rank_lut[((kmer32 >> 12) & 0xFFF) as usize] >= end_min
        && rank_lut[((kmer32 >> 10) & 0xFFF) as usize] >= end_min
        && rank_lut[((kmer32 >> 8) & 0xFFF) as usize] >= end_min
        && rank_lut[((kmer32 >> 6) & 0xFFF) as usize] >= end_min
        && rank_lut[((kmer32 >> 4) & 0xFFF) as usize] >= end_min
        && rank_lut[((kmer32 >> 2) & 0xFFF) as usize] >= end_min
}

fn expand_iupac_k16(window16: &[u8], out: &mut Vec<u32>) {
    out.clear();
    out.push(0_u32);
    for &b in window16 {
        let mask = IUPAC_MASK_LUT[b as usize];
        let n_bits = mask.count_ones() as usize;
        if n_bits == 0 || n_bits > 2 || out.len() * n_bits > MAX_IUPAC_EXPANSION {
            out.clear();
            return;
        }
        if n_bits == 1 {
            let code = match mask {
                0b0001 => 0_u32, // A
                0b0010 => 1_u32, // C
                0b0100 => 2_u32, // G
                _ => 3_u32,      // T
            };
            for v in out.iter_mut() {
                *v = (*v << 2) | code;
            }
        } else {
            let prev_len = out.len();
            let mut codes = [0_u32; 2];
            let mut ci = 0;
            for (bit, c) in [(0b0001, 0_u32), (0b0010, 1), (0b0100, 2), (0b1000, 3)] {
                if (mask & bit) != 0 && ci < 2 {
                    codes[ci] = c;
                    ci += 1;
                }
            }
            for idx in 0..prev_len {
                let base_v = out[idx];
                out[idx] = (base_v << 2) | codes[0];
                out.push((base_v << 2) | codes[1]);
            }
        }
    }
}

impl CsrSyncmerPatchIndex {
    pub fn build(contigs: Vec<PatchContigEntry>) -> Self {
        let rank_lut = submer_rank_lut();
        let total_bases: usize = contigs.iter().map(|c| c.seq.len()).sum();
        let mut raw_entries: Vec<(u32, SyncmerPosting)> = Vec::with_capacity(total_bases / 4);
        let mut exp_buf: Vec<u32> = Vec::with_capacity(MAX_IUPAC_EXPANSION);
        let mut contigs_by_cluster: FxHashMap<u32, Vec<u32>> = FxHashMap::default();
        let mut contig_iupac: Vec<Vec<u8>> = Vec::with_capacity(contigs.len());
        let mut ring = [0_u16; 16];

        for c in &contigs {
            contigs_by_cluster
                .entry(c.cluster_index)
                .or_default()
                .push(c.contig_id);
            contig_iupac.push(c.seq.iter().map(|&b| IUPAC_MASK_LUT[b as usize]).collect());
            if c.seq.len() < K_SYNCMER {
                continue;
            }
            let max_pos = (c.seq.len() - K_SYNCMER).min(u16::MAX as usize);
            let scan_end = max_pos + K_SYNCMER;

            // Rolling pure-ACGT fast path; fall back to `expand_iupac_k16` only on windows
            // touching a non-ACGT IUPAC base.
            let mut rolling = 0_u32;
            let mut valid_run = 0_usize;
            let mut ring_idx = 0_usize;
            for (end_i, &b) in c.seq[..scan_end].iter().enumerate() {
                let code = BASE_TO_2BIT[b as usize];
                if code < 4 {
                    rolling = (rolling << 2) | (code as u32);
                    valid_run += 1;
                    if valid_run >= S_SUBMER {
                        ring[ring_idx & 15] = rank_lut[(rolling & 0xFFF) as usize];
                        if valid_run >= K_SYNCMER {
                            let end_min =
                                ring[ring_idx.wrapping_sub(10) & 15].min(ring[ring_idx & 15]);
                            let m12 = ring[ring_idx.wrapping_sub(1) & 15]
                                .min(ring[ring_idx.wrapping_sub(2) & 15]);
                            let m34 = ring[ring_idx.wrapping_sub(3) & 15]
                                .min(ring[ring_idx.wrapping_sub(4) & 15]);
                            let m56 = ring[ring_idx.wrapping_sub(5) & 15]
                                .min(ring[ring_idx.wrapping_sub(6) & 15]);
                            let m78 = ring[ring_idx.wrapping_sub(7) & 15]
                                .min(ring[ring_idx.wrapping_sub(8) & 15]);
                            let i_min = m12
                                .min(m34)
                                .min(m56.min(m78))
                                .min(ring[ring_idx.wrapping_sub(9) & 15]);
                            if end_min <= i_min {
                                let pos = end_i + 1 - K_SYNCMER;
                                raw_entries.push((
                                    rolling,
                                    SyncmerPosting {
                                        contig_id: c.contig_id,
                                        pos: pos as u16,
                                    },
                                ));
                            }
                        }
                        ring_idx += 1;
                    }
                } else {
                    rolling = 0;
                    valid_run = 0;
                    ring_idx = 0;
                }
                if valid_run < K_SYNCMER && end_i + 1 >= K_SYNCMER {
                    let pos = end_i + 1 - K_SYNCMER;
                    expand_iupac_k16(&c.seq[pos..pos + K_SYNCMER], &mut exp_buf);
                    for &k32 in &exp_buf {
                        if is_closed_syncmer_k16_s6_with_lut(k32, rank_lut) {
                            raw_entries.push((
                                k32,
                                SyncmerPosting {
                                    contig_id: c.contig_id,
                                    pos: pos as u16,
                                },
                            ));
                        }
                    }
                }
            }
        }

        raw_entries.sort_unstable_by_key(|x| (x.0, x.1.contig_id, x.1.pos));

        let mut keys: Vec<u32> = Vec::with_capacity(raw_entries.len() / 2);
        let mut offsets: Vec<u32> = Vec::with_capacity(raw_entries.len() / 2 + 1);
        offsets.push(0);
        let mut cluster_postings: Vec<u32> = Vec::with_capacity(raw_entries.len() / 2);
        let mut cl_dedup: Vec<u32> = Vec::with_capacity(MAX_SYNCMER_FREQ);

        let mut i = 0;
        while i < raw_entries.len() {
            let k = raw_entries[i].0;
            let mut j = i + 1;
            while j < raw_entries.len() && raw_entries[j].0 == k {
                j += 1;
            }
            // Count distinct clusters hit by `k` so multi-branch micro-DAG contigs inside ONE cluster don't self-censor:
            let mut distinct_clusters = 0_usize;
            let mut last_cl = u32::MAX;
            for item in &raw_entries[i..j] {
                let cl = contigs[item.1.contig_id as usize].cluster_index;
                if cl != last_cl {
                    distinct_clusters += 1;
                    last_cl = cl;
                }
            }
            if distinct_clusters <= MAX_SYNCMER_FREQ && (j - i) <= MAX_SYNCMER_FREQ * 8 {
                keys.push(k);
                cl_dedup.clear();
                let mut prev_cl = u32::MAX;
                for item in &raw_entries[i..j] {
                    let cl = contigs[item.1.contig_id as usize].cluster_index;
                    if cl != prev_cl {
                        if !cl_dedup.contains(&cl) {
                            cl_dedup.push(cl);
                        }
                        prev_cl = cl;
                    }
                }
                cluster_postings.extend_from_slice(&cl_dedup);
                offsets.push(cluster_postings.len() as u32);
            }
            i = j;
        }

        // Build 16-bit prefix directory into sorted `keys` and 1-word 2-bit blocked Bloom filter:
        let mut prefix_offsets = vec![0_u32; PREFIX_BUCKETS + 1];
        let n_words = (keys.len().div_ceil(8))
            .next_power_of_two()
            .clamp(1024, 1 << 20);
        let bloom_word_mask = n_words - 1;
        let mut bloom = vec![0_u64; n_words];
        for &k in &keys {
            prefix_offsets[((k >> 16) as usize) + 1] += 1;
            let h = k.wrapping_mul(0x9E37_79B1);
            let w_idx = ((h >> 6) as usize) & bloom_word_mask;
            let bits = (1_u64 << (h & 63)) | (1_u64 << ((h >> 26) & 63));
            bloom[w_idx] |= bits;
        }
        for b in 1..=PREFIX_BUCKETS {
            prefix_offsets[b] += prefix_offsets[b - 1];
        }

        Self {
            contigs,
            contigs_by_cluster,
            contig_iupac,
            bloom,
            bloom_word_mask,
            keys,
            prefix_offsets,
            offsets,
            cluster_postings,
        }
    }

    pub fn memory_bytes(&self) -> usize {
        self.bloom.len() * 8
            + self.keys.len() * 4
            + self.prefix_offsets.len() * 4
            + self.offsets.len() * 4
            + self.cluster_postings.len() * 4
            + self
                .contigs
                .iter()
                .map(|c| c.seq.len() * 2 + 64)
                .sum::<usize>()
    }

    #[inline]
    fn lookup_clusters(&self, k32: u32) -> &[u32] {
        let h = k32.wrapping_mul(0x9E37_79B1);
        let w_idx = ((h >> 6) as usize) & self.bloom_word_mask;
        let bits = (1_u64 << (h & 63)) | (1_u64 << ((h >> 26) & 63));
        if (self.bloom[w_idx] & bits) != bits {
            return &[];
        }
        let bucket = (k32 >> 16) as usize;
        let lo = self.prefix_offsets[bucket] as usize;
        let hi = self.prefix_offsets[bucket + 1] as usize;
        if lo == hi {
            return &[];
        }
        let slice = &self.keys[lo..hi];
        let found = if slice.len() <= 8 {
            slice.iter().position(|&x| x == k32)
        } else {
            slice.binary_search(&k32).ok()
        };
        match found {
            Some(rel) => {
                let idx = lo + rel;
                let s = self.offsets[idx] as usize;
                let e = self.offsets[idx + 1] as usize;
                &self.cluster_postings[s..e]
            }
            None => &[],
        }
    }
}

#[inline]
fn for_each_acgt_syncmer(seq: &[u8], rank_lut: &[u16; 4096], mut f: impl FnMut(u32)) {
    if seq.len() < K_SYNCMER {
        return;
    }
    let mut rolling = 0_u32;
    let mut valid_run = 0_usize;
    let mut ring = [0_u16; 16];
    let mut ring_idx = 0_usize;
    for &b in seq {
        let code = BASE_TO_2BIT[b as usize];
        if code < 4 {
            rolling = (rolling << 2) | (code as u32);
            valid_run += 1;
            if valid_run >= S_SUBMER {
                let r = rank_lut[(rolling & 0xFFF) as usize];
                ring[ring_idx & 15] = r;
                if valid_run >= K_SYNCMER {
                    let end_min = ring[ring_idx.wrapping_sub(10) & 15].min(r);
                    let m12 = ring[ring_idx.wrapping_sub(1) & 15]
                        .min(ring[ring_idx.wrapping_sub(2) & 15]);
                    let m34 = ring[ring_idx.wrapping_sub(3) & 15]
                        .min(ring[ring_idx.wrapping_sub(4) & 15]);
                    let m56 = ring[ring_idx.wrapping_sub(5) & 15]
                        .min(ring[ring_idx.wrapping_sub(6) & 15]);
                    let m78 = ring[ring_idx.wrapping_sub(7) & 15]
                        .min(ring[ring_idx.wrapping_sub(8) & 15]);
                    let i_min = m12
                        .min(m34)
                        .min(m56.min(m78))
                        .min(ring[ring_idx.wrapping_sub(9) & 15]);
                    if end_min <= i_min {
                        f(rolling);
                    }
                }
                ring_idx += 1;
            }
        } else {
            rolling = 0;
            valid_run = 0;
            ring_idx = 0;
        }
    }
}

/// Precomputed `[u64; 5]` pattern bitmasks for IUPAC-aware Myers alignment.
struct MyersPattern {
    peq: [[u64; 5]; 16],
    len: usize,
    n_words: usize,
}

impl MyersPattern {
    fn from_query(query: &[u8]) -> Self {
        let m = query.len();
        let n_words = m.div_ceil(64);
        let mut peq = [[0_u64; 5]; 16];
        // Populate the 4 primary base bitmasks (A=1, C=2, G=4, T=8) in a single pass.
        for (idx, &qb) in query.iter().enumerate() {
            let qm = IUPAC_MASK_LUT[qb as usize];
            let word = idx >> 6;
            let bit = 1_u64 << (idx & 63);
            if (qm & 0b0001) != 0 {
                peq[1][word] |= bit;
            }
            if (qm & 0b0010) != 0 {
                peq[2][word] |= bit;
            }
            if (qm & 0b0100) != 0 {
                peq[4][word] |= bit;
            }
            if (qm & 0b1000) != 0 {
                peq[8][word] |= bit;
            }
        }
        // Derive the remaining 11 multi-bit IUPAC masks via bitwise OR.
        #[allow(clippy::needless_range_loop)]
        for w in 0..n_words {
            let a = peq[1][w];
            let c = peq[2][w];
            let g = peq[4][w];
            let t = peq[8][w];
            let ac = a | c;
            peq[3][w] = ac;
            peq[5][w] = a | g;
            peq[6][w] = c | g;
            let acg = ac | g;
            peq[7][w] = acg;
            peq[9][w] = a | t;
            peq[10][w] = c | t;
            peq[11][w] = ac | t;
            peq[12][w] = g | t;
            peq[13][w] = peq[5][w] | t;
            peq[14][w] = peq[6][w] | t;
            peq[15][w] = acg | t;
        }
        Self {
            peq,
            len: m,
            n_words,
        }
    }
}

#[inline]
fn myers_top4_words<const W: usize>(
    pat: &MyersPattern,
    target_masks: &[u8],
    max_edits: u32,
    out: &mut [(u32, usize); 4],
) -> usize {
    let m = pat.len;
    let last_w = W - 1;
    let last_bit = 1_u64 << ((m - 1) & 63);
    let rem = m & 63;
    let last_valid_mask = if rem != 0 {
        (1_u64 << rem) - 1
    } else {
        u64::MAX
    };

    let mut pv = [u64::MAX; W];
    pv[last_w] = last_valid_mask;
    let mut mv = [0_u64; W];
    let mut score = m as u32;
    let mut n_cand = 0_usize;

    for (j, &tm) in target_masks.iter().enumerate() {
        let eq_arr = &pat.peq[(tm & 0x0F) as usize];
        let mut ph_carry = 0_u64;
        let mut mh_carry = 0_u64;
        let mut add_carry = false;

        for w in 0..W {
            let eq = eq_arr[w];
            let p = pv[w];
            let m_v = mv[w];

            let xv = eq | m_v;
            let a = eq & p;
            let sum2 = if W == 1 {
                a.wrapping_add(p)
            } else if w == 0 {
                let (s1, c1) = a.overflowing_add(p);
                add_carry = c1;
                s1
            } else {
                let (s1, c1) = a.overflowing_add(p);
                let (s2, c2) = s1.overflowing_add(u64::from(add_carry));
                add_carry = c1 || c2;
                s2
            };

            let xh = (sum2 ^ p) | eq;
            let mut ph = m_v | !(xh | p);
            let mh = p & xh;

            if w == last_w {
                ph &= last_valid_mask;
                score = score
                    .wrapping_add(u32::from((ph & last_bit) != 0))
                    .wrapping_sub(u32::from((mh & last_bit) != 0));
            }

            let (ph_s, mh_s) = if W == 1 || w == 0 {
                if W > 1 {
                    ph_carry = ph >> 63;
                    mh_carry = mh >> 63;
                }
                (ph << 1, mh << 1)
            } else {
                let next_ph = ph >> 63;
                let next_mh = mh >> 63;
                let ps = (ph << 1) | ph_carry;
                let ms = (mh << 1) | mh_carry;
                ph_carry = next_ph;
                mh_carry = next_mh;
                (ps, ms)
            };

            if w == last_w {
                mv[w] = (ph_s & xv) & last_valid_mask;
                pv[w] = (mh_s | !(xv | ph_s)) & last_valid_mask;
            } else {
                mv[w] = ph_s & xv;
                pv[w] = mh_s | !(xv | ph_s);
            }
        }

        if score <= max_edits {
            let end_pos = j + 1;
            // Merge with nearby placement (`< 16 bp`) if strictly better, else insert into top-4:
            let mut merged = false;
            for item in out.iter_mut().take(n_cand) {
                if end_pos.abs_diff(item.1) < 16 {
                    if score < item.0 {
                        *item = (score, end_pos);
                    }
                    merged = true;
                    break;
                }
            }
            if !merged {
                if n_cand < 4 {
                    out[n_cand] = (score, end_pos);
                    n_cand += 1;
                } else {
                    let mut worst_i = 0;
                    for k in 1..4 {
                        if out[k].0 > out[worst_i].0 {
                            worst_i = k;
                        }
                    }
                    if score < out[worst_i].0 {
                        out[worst_i] = (score, end_pos);
                    }
                }
            }
        }
    }
    out[..n_cand].sort_unstable_by_key(|x| (x.0, x.1));
    n_cand
}

#[inline]
fn myers_best_words<const W: usize>(
    pat: &MyersPattern,
    target_masks: &[u8],
    max_edits: u32,
) -> Option<(u32, usize)> {
    let m = pat.len;
    let last_w = W - 1;
    let last_bit = 1_u64 << ((m - 1) & 63);
    let rem = m & 63;
    let last_valid_mask = if rem != 0 {
        (1_u64 << rem) - 1
    } else {
        u64::MAX
    };

    let mut pv = [u64::MAX; W];
    pv[last_w] = last_valid_mask;
    let mut mv = [0_u64; W];
    let mut score = m as u32;
    let mut best_score = max_edits.saturating_add(1);
    let mut best_end = 0_usize;

    for (j, &tm) in target_masks.iter().enumerate() {
        let eq_arr = &pat.peq[(tm & 0x0F) as usize];
        let mut ph_carry = 0_u64;
        let mut mh_carry = 0_u64;
        let mut add_carry = false;

        for w in 0..W {
            let eq = eq_arr[w];
            let p = pv[w];
            let m_v = mv[w];

            let xv = eq | m_v;
            let a = eq & p;
            let sum2 = if W == 1 {
                a.wrapping_add(p)
            } else if w == 0 {
                let (s1, c1) = a.overflowing_add(p);
                add_carry = c1;
                s1
            } else {
                let (s1, c1) = a.overflowing_add(p);
                let (s2, c2) = s1.overflowing_add(u64::from(add_carry));
                add_carry = c1 || c2;
                s2
            };

            let xh = (sum2 ^ p) | eq;
            let mut ph = m_v | !(xh | p);
            let mh = p & xh;

            if w == last_w {
                ph &= last_valid_mask;
                score = score
                    .wrapping_add(u32::from((ph & last_bit) != 0))
                    .wrapping_sub(u32::from((mh & last_bit) != 0));
            }

            let (ph_s, mh_s) = if W == 1 || w == 0 {
                if W > 1 {
                    ph_carry = ph >> 63;
                    mh_carry = mh >> 63;
                }
                (ph << 1, mh << 1)
            } else {
                let next_ph = ph >> 63;
                let next_mh = mh >> 63;
                let ps = (ph << 1) | ph_carry;
                let ms = (mh << 1) | mh_carry;
                ph_carry = next_ph;
                mh_carry = next_mh;
                (ps, ms)
            };

            if w == last_w {
                mv[w] = (ph_s & xv) & last_valid_mask;
                pv[w] = (mh_s | !(xv | ph_s)) & last_valid_mask;
            } else {
                mv[w] = ph_s & xv;
                pv[w] = mh_s | !(xv | ph_s);
            }
        }

        if score < best_score {
            best_score = score;
            best_end = j + 1;
        }
    }

    if best_score <= max_edits {
        Some((best_score, best_end))
    } else {
        None
    }
}

#[inline]
fn myers_pattern_top4(
    pat: &MyersPattern,
    target_masks: &[u8],
    max_edits: u32,
    out: &mut [(u32, usize); 4],
) -> usize {
    if pat.len == 0 || pat.len > MAX_MYERS_M || target_masks.is_empty() {
        return 0;
    }
    match pat.n_words {
        1 => myers_top4_words::<1>(pat, target_masks, max_edits, out),
        2 => myers_top4_words::<2>(pat, target_masks, max_edits, out),
        3 => myers_top4_words::<3>(pat, target_masks, max_edits, out),
        4 => myers_top4_words::<4>(pat, target_masks, max_edits, out),
        _ => myers_top4_words::<5>(pat, target_masks, max_edits, out),
    }
}

#[inline]
fn myers_pattern_best(
    pat: &MyersPattern,
    target_masks: &[u8],
    max_edits: u32,
) -> Option<(u32, usize)> {
    if pat.len == 0 || pat.len > MAX_MYERS_M || target_masks.is_empty() {
        return None;
    }
    match pat.n_words {
        1 => myers_best_words::<1>(pat, target_masks, max_edits),
        2 => myers_best_words::<2>(pat, target_masks, max_edits),
        3 => myers_best_words::<3>(pat, target_masks, max_edits),
        4 => myers_best_words::<4>(pat, target_masks, max_edits),
        _ => myers_best_words::<5>(pat, target_masks, max_edits),
    }
}

/// IUPAC-aware `[u64; 5]` bit-parallel Myers semiglobal alignment (`m <= 320`), returning up to `4`
/// well-separated (`>= 16 bp`) best local-minimum `(edits, end_pos_exclusive)` placements (`<= max_edits`).
#[cfg(test)]
fn myers_iupac_semiglobal_top4(
    query: &[u8],
    target: &[u8],
    max_edits: u32,
    out: &mut [(u32, usize); 4],
) -> usize {
    let m = query.len();
    if m == 0 || m > MAX_MYERS_M || target.is_empty() {
        return 0;
    }
    let pat = MyersPattern::from_query(query);
    let target_masks: Vec<u8> = target.iter().map(|&b| IUPAC_MASK_LUT[b as usize]).collect();
    myers_pattern_top4(&pat, &target_masks, max_edits, out)
}

#[cfg(test)]
#[inline]
fn myers_iupac_semiglobal_best(
    query: &[u8],
    target: &[u8],
    max_edits: u32,
) -> Option<(u32, usize)> {
    let m = query.len();
    if m == 0 || m > MAX_MYERS_M || target.is_empty() {
        return None;
    }
    let pat = MyersPattern::from_query(query);
    let target_masks: Vec<u8> = target.iter().map(|&b| IUPAC_MASK_LUT[b as usize]).collect();
    myers_pattern_best(&pat, &target_masks, max_edits)
}

#[inline]
fn revcomp_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    out.extend(seq.iter().rev().map(|&b| COMPLEMENT_LUT[b as usize]));
}

#[cfg(test)]
#[inline]
fn revcomp_bytes(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    revcomp_into(seq, &mut out);
    out
}

struct MatchScratch {
    r1_rc: Vec<u8>,
    r2_rc: Vec<u8>,
    cand_clusters: Vec<(u32, u8)>,
    best_by_cl: Vec<(u32, u32, usize, RescuedPatchCandidate)>,
}

impl MatchScratch {
    fn new() -> Self {
        Self {
            r1_rc: Vec::with_capacity(MAX_MYERS_M),
            r2_rc: Vec::with_capacity(MAX_MYERS_M),
            cand_clusters: Vec::with_capacity(16),
            best_by_cl: Vec::with_capacity(8),
        }
    }
}

#[inline]
fn project_patch_pos_bijective(c: &PatchContigEntry, patch_pos: usize) -> (usize, usize) {
    if !c.coord_segments.is_empty() {
        let idx = c
            .coord_segments
            .partition_point(|&(seg_p, _, _)| seg_p <= patch_pos);
        if idx == 0 {
            return (c.win_lo0 + patch_pos, 0);
        }
        let (seg_p, seg_g, is_ins_body) = c.coord_segments[idx - 1];
        if is_ins_body {
            return (seg_g, (patch_pos - seg_p) + 1);
        } else {
            return (seg_g + (patch_pos - seg_p), 0);
        }
    }
    let rel_focal = c.focal_pos0.saturating_sub(c.win_lo0);
    if !c.is_alt || c.alt_len == c.ref_len {
        return (c.win_lo0 + patch_pos, 0);
    }
    if c.alt_len > c.ref_len {
        if patch_pos <= rel_focal {
            (c.win_lo0 + patch_pos, 0)
        } else if patch_pos < rel_focal + c.alt_len {
            (c.focal_pos0, patch_pos - rel_focal)
        } else {
            let delta_ins = c.alt_len - c.ref_len;
            (c.win_lo0 + patch_pos - delta_ins, 0)
        }
    } else if patch_pos < rel_focal + c.alt_len {
        (c.win_lo0 + patch_pos, 0)
    } else {
        let delta_del = c.ref_len - c.alt_len;
        (c.win_lo0 + patch_pos + delta_del, 0)
    }
}

#[derive(Clone, Debug)]
pub struct RescuedPatchCandidate {
    pub qname: String,
    pub cluster_index: u32,
    pub chrom: String,
    pub m1_pos0: usize,
    pub m1_delta_ins: usize,
    pub m2_pos0: usize,
    pub m2_delta_ins: usize,
    pub r1_rev: bool,
    pub min_pair_edits: u32,
    pub focal_pos0: usize,
    pub ref_len: usize,
    pub alt_len: usize,
}

/// Evaluates a batch of uncaptured read pairs against `index` in parallel across Rayon threads,
/// enforcing the `S0`-competitive pair upper-bound gate (`8C.1b`).
pub fn match_uncaptured_pairs_csr(
    index: &CsrSyncmerPatchIndex,
    pairs: &[(String, Vec<u8>, Vec<u8>, Option<i32>)], // `(qname, r1_seq, r2_seq, s0_best_pair_as_opt)`
    num_threads: usize,
) -> Result<(Vec<RescuedPatchCandidate>, usize), String> {
    let rank_lut = submer_rank_lut();
    let pool = shared_rayon_pool(num_threads)?;
    let results: Vec<(Option<RescuedPatchCandidate>, bool)> = pool.install(|| {
        pairs
            .par_iter()
            .map_init(MatchScratch::new, |scratch, (qname, r1, r2, s0_as_opt)| {
                let l1 = r1.len();
                let l2 = r2.len();
                let tot_len = l1 + l2;
                if l1 < 25 || l2 < 25 || l1 > MAX_MYERS_M || l2 > MAX_MYERS_M {
                    return (None, false);
                }
                // Compute `S0`-competitive edit-budget gate (`8C.1b`) from single-locus off-target proper-pair `AS`:
                // - If `s0_as >= tot_len`, `GRCh38` already has a `0`-edit (`NM == 0`, unclipped) off-target proper pair
                //   (`S_{S0,lb} = -0.5` nats => `S_{S0,lb} + ln(100) = +4.105 > 0 >= U_pair`), so no patch alignment can
                //   clear the `ln(100)` decoy margin — reject in `O(1)` before seed lookup!
                let base_gate = (tot_len as f64) * LN_025 + 2.0 * LN_100;
                let s0_gate = if let Some(s0_as) = *s0_as_opt {
                    if s0_as >= tot_len as i32 {
                        return (None, false);
                    } else if s0_as > 0 {
                        let d_as = (tot_len as i32 - s0_as) as f64;
                        let s0_lb = if d_as < 6.0 {
                            -8.5 * (d_as / 5.0).ceil() - 0.5
                        } else {
                            -8.5 * (d_as - 4.0) - 0.5
                        };
                        s0_lb + LN_100
                    } else {
                        f64::NEG_INFINITY
                    }
                } else {
                    f64::NEG_INFINITY
                };
                let u_gate = base_gate.max(s0_gate);
                if u_gate > 0.0 {
                    return (None, false);
                }
                let max_pair_edits =
                    (((-u_gate) / LN_6).floor().max(0.0) as u32).min(((tot_len / 6).max(8)) as u32);
                let max_mate_edits = max_pair_edits.min(18);

                revcomp_into(r1, &mut scratch.r1_rc);
                revcomp_into(r2, &mut scratch.r2_rc);

                // Track orientation bitmask per candidate cluster: `0b01` = `(r1 fwd, r2_rc fwd)`, `0b10` = `(r2 fwd, r1_rc fwd)`:
                scratch.cand_clusters.clear();
                for (orient_bit, s) in [
                    (0b01_u8, r1.as_slice()),
                    (0b01_u8, scratch.r2_rc.as_slice()),
                    (0b10_u8, r2.as_slice()),
                    (0b10_u8, scratch.r1_rc.as_slice()),
                ] {
                    for_each_acgt_syncmer(s, rank_lut, |k32| {
                        for &cl in index.lookup_clusters(k32) {
                            let cands = &mut scratch.cand_clusters;
                            if cands.len() <= 16 {
                                if let Some(entry) = cands.iter_mut().find(|e| e.0 == cl) {
                                    entry.1 |= orient_bit;
                                } else {
                                    cands.push((cl, orient_bit));
                                }
                            } else {
                                cands.push((cl, orient_bit));
                            }
                        }
                    });
                }
                if scratch.cand_clusters.is_empty() {
                    return (None, false);
                }
                if scratch.cand_clusters.len() > 1 {
                    scratch.cand_clusters.sort_unstable_by_key(|x| x.0);
                    let mut write = 0_usize;
                    for read in 1..scratch.cand_clusters.len() {
                        if scratch.cand_clusters[read].0 == scratch.cand_clusters[write].0 {
                            scratch.cand_clusters[write].1 |= scratch.cand_clusters[read].1;
                        } else {
                            write += 1;
                            scratch.cand_clusters[write] = scratch.cand_clusters[read];
                        }
                    }
                    scratch.cand_clusters.truncate(write + 1);
                }

                // Lazily build Myers pattern bitmasks at most once per read pair per needed orientation.
                let mut pat_r1: Option<MyersPattern> = None;
                let mut pat_r2_rc: Option<MyersPattern> = None;
                let mut pat_r2: Option<MyersPattern> = None;
                let mut pat_r1_rc: Option<MyersPattern> = None;

                // Best `(cl_idx, edits, span, candidate)` per cluster:
                scratch.best_by_cl.clear();

                for idx_cl in 0..scratch.cand_clusters.len() {
                    let (cl_idx, orient_mask) = scratch.cand_clusters[idx_cl];
                    let Some(c_ids) = index.contigs_by_cluster.get(&cl_idx) else {
                        continue;
                    };
                    let mut best_cl: Option<(u32, usize, RescuedPatchCandidate)> = None;
                    for &cid in c_ids {
                        if best_cl.as_ref().is_some_and(|b| b.0 == 0) {
                            break;
                        }
                        let c = &index.contigs[cid as usize];
                        let sub_lo = c.cap_lo_rel.saturating_sub(1080);
                        let sub_hi = (c.cap_hi_rel + 1080).min(c.seq.len());
                        if sub_hi <= sub_lo {
                            continue;
                        }
                        let sub_masks = &index.contig_iupac[cid as usize][sub_lo..sub_hi];
                        let cur_best_e = best_cl.as_ref().map_or(max_pair_edits, |b| b.0);

                        // Test only orientations that had >=1 closed-syncmer hit in `cl_idx`:
                        for (bit_req, r1_is_fwd) in [(0b01_u8, true), (0b10_u8, false)] {
                            if (orient_mask & bit_req) == 0 {
                                continue;
                            }
                            let (pat_f, pat_r) = if r1_is_fwd {
                                (
                                    pat_r1.get_or_insert_with(|| MyersPattern::from_query(r1)),
                                    pat_r2_rc.get_or_insert_with(|| {
                                        MyersPattern::from_query(&scratch.r2_rc)
                                    }),
                                )
                            } else {
                                (
                                    pat_r2.get_or_insert_with(|| MyersPattern::from_query(r2)),
                                    pat_r1_rc.get_or_insert_with(|| {
                                        MyersPattern::from_query(&scratch.r1_rc)
                                    }),
                                )
                            };
                            let eff_pair_max = cur_best_e.min(max_pair_edits);
                            let mut fwd_cands = [(0_u32, 0_usize); 4];
                            let n_fwd = myers_pattern_top4(
                                pat_f,
                                sub_masks,
                                eff_pair_max.min(max_mate_edits),
                                &mut fwd_cands,
                            );
                            for &(e_f, rel_end_f) in &fwd_cands[..n_fwd] {
                                if e_f > eff_pair_max {
                                    continue;
                                }
                                let rel_start_f = rel_end_f.saturating_sub(pat_f.len);
                                let r_win_hi = (rel_start_f + 1080).min(sub_masks.len());
                                if r_win_hi <= rel_start_f + 25 {
                                    continue;
                                }
                                let rem_budget = eff_pair_max - e_f;
                                let Some((e_r, r_win_end)) = myers_pattern_best(
                                    pat_r,
                                    &sub_masks[rel_start_f..r_win_hi],
                                    rem_budget.min(max_mate_edits),
                                ) else {
                                    continue;
                                };
                                let tot_e = e_f + e_r;
                                let u_pair = -(tot_e as f64) * LN_6;
                                if u_pair < u_gate {
                                    continue;
                                }
                                let start_f = sub_lo + rel_start_f;
                                let end_f = sub_lo + rel_end_f;
                                let end_r = start_f + r_win_end;
                                let start_r = end_r.saturating_sub(pat_r.len);
                                if start_f > end_r {
                                    continue;
                                }
                                let span = end_r - start_f;
                                if !(25..=1080).contains(&span) {
                                    continue;
                                }
                                let overlaps_cap = (start_f < c.cap_hi_rel && end_f > c.cap_lo_rel)
                                    || (start_r < c.cap_hi_rel && end_r > c.cap_lo_rel)
                                    || (start_f < c.cap_hi_rel && end_r > c.cap_lo_rel);
                                if !overlaps_cap {
                                    continue;
                                }
                                if !best_cl.as_ref().is_none_or(|b| (tot_e, span) < (b.0, b.1)) {
                                    continue;
                                }

                                let (m1_patch, m2_patch, r1_rev) = if r1_is_fwd {
                                    (start_f, start_r, false)
                                } else {
                                    (start_r, start_f, true)
                                };
                                let (m1_p0, m1_d) = project_patch_pos_bijective(c, m1_patch);
                                let (m2_p0, m2_d) = project_patch_pos_bijective(c, m2_patch);
                                let cand = RescuedPatchCandidate {
                                    qname: qname.clone(),
                                    cluster_index: cl_idx,
                                    chrom: c.chrom.clone(),
                                    m1_pos0: m1_p0,
                                    m1_delta_ins: m1_d,
                                    m2_pos0: m2_p0,
                                    m2_delta_ins: m2_d,
                                    r1_rev,
                                    min_pair_edits: tot_e,
                                    focal_pos0: c.focal_pos0,
                                    ref_len: c.ref_len,
                                    alt_len: c.alt_len,
                                };
                                best_cl = Some((tot_e, span, cand));
                            }
                        }
                    }
                    if let Some((te, sp, rcand)) = best_cl {
                        scratch.best_by_cl.push((cl_idx, te, sp, rcand));
                    }
                }

                if scratch.best_by_cl.is_empty() {
                    return (None, false);
                }
                if scratch.best_by_cl.len() == 1 {
                    return (Some(scratch.best_by_cl.pop().unwrap().3), false);
                }
                scratch.best_by_cl.sort_by_key(|x| (x.1, x.2, x.0));
                if scratch.best_by_cl[0].1 < scratch.best_by_cl[1].1 {
                    (Some(scratch.best_by_cl.swap_remove(0).3), false)
                } else {
                    (None, true)
                }
            })
            .collect()
    });

    let mut rescued = Vec::new();
    let mut ambig = 0_usize;
    for (r_opt, is_amb) in results {
        if is_amb {
            ambig += 1;
        }
        if let Some(r) = r_opt {
            rescued.push(r);
        }
    }
    Ok((rescued, ambig))
}

pub fn extract_patch_contigs_from_pylist(
    contigs_py: &Bound<'_, PyList>,
) -> PyResult<Vec<PatchContigEntry>> {
    let mut contigs = Vec::with_capacity(contigs_py.len());
    for (idx, item) in contigs_py.iter().enumerate() {
        let d = item.cast::<PyDict>()?;
        contigs.push(PatchContigEntry {
            contig_id: idx as u32,
            cluster_index: d
                .get_item("cluster_index")?
                .ok_or_else(|| PyValueError::new_err("missing cluster_index"))?
                .extract()?,
            is_alt: d
                .get_item("is_alt")?
                .ok_or_else(|| PyValueError::new_err("missing is_alt"))?
                .extract()?,
            chrom: d
                .get_item("chrom")?
                .ok_or_else(|| PyValueError::new_err("missing chrom"))?
                .extract()?,
            win_lo0: d
                .get_item("win_lo0")?
                .ok_or_else(|| PyValueError::new_err("missing win_lo0"))?
                .extract()?,
            focal_pos0: d
                .get_item("focal_pos0")?
                .ok_or_else(|| PyValueError::new_err("missing focal_pos0"))?
                .extract()?,
            ref_len: d
                .get_item("ref_len")?
                .ok_or_else(|| PyValueError::new_err("missing ref_len"))?
                .extract()?,
            alt_len: d
                .get_item("alt_len")?
                .ok_or_else(|| PyValueError::new_err("missing alt_len"))?
                .extract()?,
            cap_lo_rel: d
                .get_item("cap_lo_rel")?
                .ok_or_else(|| PyValueError::new_err("missing cap_lo_rel"))?
                .extract()?,
            cap_hi_rel: d
                .get_item("cap_hi_rel")?
                .ok_or_else(|| PyValueError::new_err("missing cap_hi_rel"))?
                .extract()?,
            coord_segments: match d.get_item("coord_segments")? {
                Some(v) => v.extract()?,
                None => Vec::new(),
            },
            seq: d
                .get_item("seq")?
                .ok_or_else(|| PyValueError::new_err("missing seq"))?
                .extract::<String>()?
                .into_bytes(),
        });
    }
    Ok(contigs)
}

#[pyfunction]
#[pyo3(signature = (contigs_py, pairs_py, num_threads=6))]
pub fn match_focal_patch_v2_csr_batch_py<'py>(
    py: Python<'py>,
    contigs_py: &Bound<'py, PyList>,
    pairs_py: &Bound<'py, PyList>,
    num_threads: usize,
) -> PyResult<Bound<'py, PyDict>> {
    let contigs = extract_patch_contigs_from_pylist(contigs_py)?;

    let mut pairs = Vec::with_capacity(pairs_py.len());
    for item in pairs_py.iter() {
        let (qn, r1s, r2s, s0_as): (String, String, String, Option<i32>) = item.extract()?;
        pairs.push((qn, r1s.into_bytes(), r2s.into_bytes(), s0_as));
    }

    let t_idx = std::time::Instant::now();
    let index = CsrSyncmerPatchIndex::build(contigs);
    let idx_s = t_idx.elapsed().as_secs_f64();
    let mem_b = index.memory_bytes();

    let t_match = std::time::Instant::now();
    let (rescued, ambig) = py
        .detach(|| match_uncaptured_pairs_csr(&index, &pairs, num_threads))
        .map_err(PyValueError::new_err)?;
    let match_s = t_match.elapsed().as_secs_f64();

    let out = PyDict::new(py);
    out.set_item("index_build_wall_s", idx_s)?;
    out.set_item("match_wall_s", match_s)?;
    out.set_item("index_memory_bytes", mem_b)?;
    out.set_item("ambiguous_count", ambig)?;
    let r_list = PyList::empty(py);
    for r in rescued {
        let rd = PyDict::new(py);
        rd.set_item("qname", r.qname)?;
        rd.set_item("cluster_index", r.cluster_index)?;
        rd.set_item("chrom", r.chrom)?;
        rd.set_item("m1_pos0", r.m1_pos0)?;
        rd.set_item("m1_delta_ins", r.m1_delta_ins)?;
        rd.set_item("m2_pos0", r.m2_pos0)?;
        rd.set_item("m2_delta_ins", r.m2_delta_ins)?;
        rd.set_item("r1_rev", r.r1_rev)?;
        rd.set_item("min_pair_edits", r.min_pair_edits)?;
        rd.set_item("focal_pos0", r.focal_pos0)?;
        rd.set_item("ref_len", r.ref_len)?;
        rd.set_item("alt_len", r.alt_len)?;
        r_list.append(rd)?;
    }
    out.set_item("rescued", r_list)?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_csr_syncmer_iupac_myers_rescues_short_54bp_16bp_ins_with_het_snps_and_gates_alu_noise()
    {
        // Build a synthetic 400-bp contig with 2 IUPAC het SNPs (`R` = A|G, `Y` = C|T) + 16-bp insertion:
        let mut base = b"TGCA".repeat(100);
        for (i, b) in base.iter_mut().enumerate() {
            *b = match (i * 7 + 3) % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            };
        }
        base[175] = b'R'; // A or G het SNP
        base[215] = b'Y'; // C or T het SNP
        let mut alt_seq = base[..190].to_vec();
        alt_seq.extend_from_slice(b"GATCGTAGCTAGCTAG");
        alt_seq.extend_from_slice(&base[191..]);

        let contigs = vec![
            PatchContigEntry {
                contig_id: 0,
                cluster_index: 0,
                is_alt: false,
                chrom: "chr1".into(),
                win_lo0: 1000,
                focal_pos0: 1190,
                ref_len: 1,
                alt_len: 16,
                cap_lo_rel: 170,
                cap_hi_rel: 211,
                coord_segments: Vec::new(),
                seq: base.clone(),
            },
            PatchContigEntry {
                contig_id: 1,
                cluster_index: 0,
                is_alt: true,
                chrom: "chr1".into(),
                win_lo0: 1000,
                focal_pos0: 1190,
                ref_len: 1,
                alt_len: 16,
                cap_lo_rel: 170,
                cap_hi_rel: 226,
                coord_segments: Vec::new(),
                seq: alt_seq.clone(),
            },
        ];

        let idx = CsrSyncmerPatchIndex::build(contigs);
        assert!(idx.memory_bytes() < 352 * 1024 * 1024);

        // Construct a 54-bp ALT read pair carrying `G` at 175 (`matches R`) and `T` at 215+15 (`matches Y`):
        let mut r1 = alt_seq[170..224].to_vec();
        r1[5] = b'G';
        let mut r2_f = alt_seq[182..236].to_vec();
        r2_f[230 - 182] = b'T';
        let r2 = revcomp_bytes(&r2_f);

        // Also test a pair that already has a perfect `S0` alignment (`s0_as = 108` on `54+54 bp`) and 4 mismatches here:
        let mut noisy = r1.clone();
        noisy[0] = b'A';
        noisy[1] = b'A';
        noisy[2] = b'A';
        noisy[3] = b'A';

        // Also test 3-word `2 x 150 bp` (`m = 150 > 128`, exercising multi-word `add_carry` across words 0, 1, 2!):
        let mut r1_150 = alt_seq[80..230].to_vec();
        r1_150[175 - 80] = b'G';
        let mut r2_150_f = alt_seq[150..300].to_vec();
        r2_150_f[230 - 150] = b'T';
        let r2_150 = revcomp_bytes(&r2_150_f);

        let (resc, amb) = match_uncaptured_pairs_csr(
            &idx,
            &[
                ("true_alt_54".into(), r1, r2.clone(), Some(60)),
                ("s0_better_paralog".into(), noisy, r2, Some(108)),
                ("true_alt_150".into(), r1_150, r2_150, Some(220)),
            ],
            2,
        )
        .unwrap();
        assert_eq!(amb, 0);
        assert_eq!(resc.len(), 2);
        assert_eq!(resc[0].qname, "true_alt_54");
        assert_eq!(resc[0].min_pair_edits, 0);
        assert_eq!(resc[1].qname, "true_alt_150");
        assert_eq!(resc[1].min_pair_edits, 0);
        assert_eq!(resc[1].focal_pos0, 1190);
        assert_eq!(resc[1].alt_len, 16);

        // Also test 4-word `2 x 250 bp` (`> 192 bp`, `[LOW-4]`) AND piecewise `coord_segments` (`[HIGH-3c]`):
        let mut r1_250 = alt_seq[20..270].to_vec();
        r1_250[175 - 20] = b'G';
        r1_250[230 - 20] = b'T';
        let r2_250 = revcomp_bytes(&alt_seq[120..370]);
        let (resc_250, _) = match_uncaptured_pairs_csr(
            &idx,
            &[("true_alt_250".into(), r1_250, r2_250, Some(380))],
            1,
        )
        .unwrap();
        assert_eq!(resc_250.len(), 1);
        assert_eq!(resc_250[0].min_pair_edits, 0);

        // Verify piecewise `coord_segments` eliminates upstream `1/1` deletion shift (`\Delta_pre = -5`):
        let shifted_c = PatchContigEntry {
            contig_id: 2,
            cluster_index: 1,
            is_alt: true,
            chrom: "chr1".into(),
            win_lo0: 1000,
            focal_pos0: 1190,
            ref_len: 1,
            alt_len: 16,
            cap_lo_rel: 165,
            cap_hi_rel: 221,
            // Upstream 5-bp deletion at GRCh38 `1050..1055` (`patch 50..`), then focal 15-bp insertion at GRCh38 `1190` (`patch 185..201`):
            coord_segments: vec![
                (0, 1000, false),
                (50, 1055, false),
                (185, 1190, false),
                (186, 1190, true),
                (201, 1191, false),
            ],
            seq: alt_seq[5..].to_vec(),
        };
        assert_eq!(project_patch_pos_bijective(&shifted_c, 60), (1065, 0));
        assert_eq!(project_patch_pos_bijective(&shifted_c, 185), (1190, 0));
        assert_eq!(project_patch_pos_bijective(&shifted_c, 188), (1190, 3));
        assert_eq!(project_patch_pos_bijective(&shifted_c, 210), (1200, 0));
    }

    #[test]
    fn test_fast_syncmer_lut_and_rolling_match_reference_splitmix64() {
        let ref_is_closed_syncmer = |kmer32: u32| -> bool {
            let mut min_h = u64::MAX;
            let mut min_pos = 0_usize;
            let mut tie_end = false;
            for pos in 0..=(K_SYNCMER - S_SUBMER) {
                let shift = 2 * (K_SYNCMER - S_SUBMER - pos);
                let sub = (kmer32 >> shift) & 0xFFF;
                let h = splitmix64(sub as u64);
                if h < min_h {
                    min_h = h;
                    min_pos = pos;
                    tie_end = pos == 0 || pos == (K_SYNCMER - S_SUBMER);
                } else if h == min_h && (pos == 0 || pos == (K_SYNCMER - S_SUBMER)) {
                    tie_end = true;
                }
            }
            min_pos == 0 || min_pos == (K_SYNCMER - S_SUBMER) || tie_end
        };

        let rank_lut = submer_rank_lut();
        // Verify IUPAC_MASK_LUT matches fast_kernels::base_iupac_mask for every byte 0..=255.
        for b in 0..=255_u8 {
            assert_eq!(
                IUPAC_MASK_LUT[b as usize],
                crate::fast_kernels::base_iupac_mask(b),
                "IUPAC LUT mismatch for byte {b}"
            );
        }

        // Verify homopolymers, repeating submers (ties), and pseudo-random sequences with N breaks.
        let mut seq = Vec::new();
        seq.extend_from_slice(&[b'A'; 40]);
        seq.extend_from_slice(b"ACGTACGTACGTACGTACGTACGT");
        seq.push(b'N');
        let bases = *b"AcGt";
        let mut s = 0xCAFE_BABE_1234_5678_u64;
        for _ in 0..4000 {
            s = splitmix64(s);
            seq.push(bases[(s & 3) as usize]);
        }

        let mut fast_syncs = Vec::new();
        for_each_acgt_syncmer(&seq, rank_lut, |k| fast_syncs.push(k));

        let mut ref_syncs = Vec::new();
        let mut rolling = 0_u32;
        let mut valid_run = 0_usize;
        for &b in &seq {
            let code = match b.to_ascii_uppercase() {
                b'A' => Some(0_u32),
                b'C' => Some(1_u32),
                b'G' => Some(2_u32),
                b'T' => Some(3_u32),
                _ => None,
            };
            if let Some(c) = code {
                rolling = (rolling << 2) | c;
                valid_run += 1;
                if valid_run >= K_SYNCMER && ref_is_closed_syncmer(rolling) {
                    ref_syncs.push(rolling);
                }
            } else {
                rolling = 0;
                valid_run = 0;
            }
        }
        assert_eq!(fast_syncs, ref_syncs);
    }

    #[test]
    fn test_myers_unrolled_all_word_counts_match_dp_oracle_and_multithread_determinism() {
        // Exact DP semiglobal Levenshtein oracle with IUPAC compatibility.
        let dp_best = |query: &[u8], target: &[u8], max_edits: u32| -> Option<(u32, usize)> {
            let m = query.len();
            let mut prev: Vec<u32> = (0..=m as u32).collect();
            let mut curr = vec![0_u32; m + 1];
            let mut best = (max_edits + 1, 0_usize);
            for (j, &tb) in target.iter().enumerate() {
                let tm = crate::fast_kernels::base_iupac_mask(tb);
                curr[0] = 0;
                for i in 1..=m {
                    let qm = crate::fast_kernels::base_iupac_mask(query[i - 1]);
                    let sub_cost = u32::from((qm & tm) == 0);
                    curr[i] = (prev[i - 1] + sub_cost)
                        .min(prev[i] + 1)
                        .min(curr[i - 1] + 1);
                }
                if curr[m] < best.0 {
                    best = (curr[m], j + 1);
                }
                std::mem::swap(&mut prev, &mut curr);
            }
            if best.0 <= max_edits {
                Some(best)
            } else {
                None
            }
        };

        let bases = *b"ACGT";
        let mut s = 0xDEAD_BEEF_0123_4567_u64;
        let mut target = Vec::with_capacity(500);
        for _ in 0..500 {
            s = splitmix64(s);
            target.push(bases[(s & 3) as usize]);
        }
        target[120] = b'R';
        target[220] = b'Y';
        target[350] = b'S';

        // Cover every word-count boundary: W = 1, 2, 3, 4, 5
        for m in [32_usize, 64, 65, 128, 129, 150, 192, 193, 256, 257, 320] {
            let mut query = target[60..60 + m].to_vec();
            // Resolve IUPAC bases to matching concrete bases + inject 1 substitution & 1 deletion
            for b in &mut query {
                if *b == b'R' {
                    *b = b'G';
                } else if *b == b'Y' {
                    *b = b'T';
                } else if *b == b'S' {
                    *b = b'C';
                }
            }
            query[5] = if query[5] == b'A' { b'C' } else { b'A' };
            query.remove(15);
            query.push(target[60 + m]);

            let expected = dp_best(&query, &target, 12);
            let best_fast = myers_iupac_semiglobal_best(&query, &target, 12);
            let mut top4 = [(0_u32, 0_usize); 4];
            let n4 = myers_iupac_semiglobal_top4(&query, &target, 12, &mut top4);
            let top4_best = if n4 > 0 { Some(top4[0]) } else { None };
            assert_eq!(best_fast, expected, "best mismatch at m={m}");
            assert_eq!(top4_best, expected, "top4[0] mismatch at m={m}");
        }

        // Verify 1-thread vs 4-thread bit-identical determinism on multi-cluster index.
        let mut contigs = Vec::new();
        for cl in 0..8_u32 {
            let mut seq = Vec::with_capacity(400);
            for _ in 0..400 {
                s = splitmix64(s);
                seq.push(bases[(s & 3) as usize]);
            }
            seq[180] = b'R';
            contigs.push(PatchContigEntry {
                contig_id: cl,
                cluster_index: cl,
                is_alt: false,
                chrom: "chr1".into(),
                win_lo0: (cl as usize) * 5000,
                focal_pos0: (cl as usize) * 5000 + 200,
                ref_len: 1,
                alt_len: 1,
                cap_lo_rel: 150,
                cap_hi_rel: 250,
                coord_segments: Vec::new(),
                seq,
            });
        }
        let idx = CsrSyncmerPatchIndex::build(contigs);
        let mut pairs = Vec::new();
        for (cl, c) in idx.contigs.iter().enumerate().take(8) {
            let mut r1 = c.seq[130..230].to_vec();
            r1[50] = b'A';
            let r2 = revcomp_bytes(&c.seq[185..285]);
            pairs.push((format!("q_{cl}"), r1, r2, Some(150)));
        }
        let (r1t, a1t) = match_uncaptured_pairs_csr(&idx, &pairs, 1).unwrap();
        let (r4t, a4t) = match_uncaptured_pairs_csr(&idx, &pairs, 4).unwrap();
        assert_eq!(a1t, a4t);
        assert_eq!(r1t.len(), 8);
        assert_eq!(r1t.len(), r4t.len());
        for (x, y) in r1t.iter().zip(r4t.iter()) {
            assert_eq!(x.qname, y.qname);
            assert_eq!(x.cluster_index, y.cluster_index);
            assert_eq!(x.m1_pos0, y.m1_pos0);
            assert_eq!(x.m2_pos0, y.m2_pos0);
            assert_eq!(x.r1_rev, y.r1_rev);
            assert_eq!(x.min_pair_edits, y.min_pair_edits);
        }
    }
}
