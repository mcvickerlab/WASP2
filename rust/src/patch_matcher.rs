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

use crate::combinatorics_cli::shared_rayon_pool;
use crate::fast_kernels::base_iupac_mask;

const K_SYNCMER: usize = 16;
const S_SUBMER: usize = 6;
const MAX_SYNCMER_FREQ: usize = 32;
const MAX_IUPAC_EXPANSION: usize = 8; // at most 3 het SNPs inside a single 16-mer (`2^3 = 8`)
const MAX_MYERS_M: usize = 320; // `[u64; 5]` stack words natively cover up to `2 x 320 bp` reads
const LN_100: f64 = 4.605_170_185_988_092;
const LN_025: f64 = -1.386_294_361_119_890_6;
const LN_6: f64 = 1.791_759_469_228_055;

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
    keys: Vec<u32>,
    offsets: Vec<u32>,
    postings: Vec<SyncmerPosting>,
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

#[inline]
fn is_closed_syncmer_k16_s6(kmer32: u32) -> bool {
    // 11 overlapping 6-mers (`12` bits each) inside 32-bit `k = 16` k-mer:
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
}

fn expand_iupac_k16(window16: &[u8], out: &mut Vec<u32>) {
    out.clear();
    out.push(0_u32);
    for &b in window16 {
        let mask = base_iupac_mask(b);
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
        let mut raw_entries: Vec<(u32, SyncmerPosting)> = Vec::new();
        let mut exp_buf: Vec<u32> = Vec::with_capacity(MAX_IUPAC_EXPANSION);
        let mut contigs_by_cluster: FxHashMap<u32, Vec<u32>> = FxHashMap::default();

        for c in &contigs {
            contigs_by_cluster
                .entry(c.cluster_index)
                .or_default()
                .push(c.contig_id);
            if c.seq.len() < K_SYNCMER {
                continue;
            }
            let max_pos = (c.seq.len() - K_SYNCMER).min(u16::MAX as usize);
            for pos in 0..=max_pos {
                expand_iupac_k16(&c.seq[pos..pos + K_SYNCMER], &mut exp_buf);
                for &k32 in &exp_buf {
                    if is_closed_syncmer_k16_s6(k32) {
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

        raw_entries.sort_unstable_by_key(|x| (x.0, x.1.contig_id, x.1.pos));

        let mut keys: Vec<u32> = Vec::new();
        let mut offsets: Vec<u32> = vec![0];
        let mut postings: Vec<SyncmerPosting> = Vec::new();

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
                for item in &raw_entries[i..j] {
                    postings.push(item.1);
                }
                offsets.push(postings.len() as u32);
            }
            i = j;
        }

        Self {
            contigs,
            contigs_by_cluster,
            keys,
            offsets,
            postings,
        }
    }

    pub fn memory_bytes(&self) -> usize {
        self.keys.len() * 4
            + self.offsets.len() * 4
            + self.postings.len() * 8
            + self.contigs.iter().map(|c| c.seq.len() + 64).sum::<usize>()
    }

    #[inline]
    fn lookup_postings(&self, k32: u32) -> &[SyncmerPosting] {
        match self.keys.binary_search(&k32) {
            Ok(idx) => {
                let s = self.offsets[idx] as usize;
                let e = self.offsets[idx + 1] as usize;
                &self.postings[s..e]
            }
            Err(_) => &[],
        }
    }
}

#[inline]
fn extract_acgt_syncmers(seq: &[u8], out: &mut Vec<u32>) {
    out.clear();
    if seq.len() < K_SYNCMER {
        return;
    }
    let mut rolling = 0_u32;
    let mut valid_run = 0_usize;
    for &b in seq {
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
            if valid_run >= K_SYNCMER && is_closed_syncmer_k16_s6(rolling) {
                out.push(rolling);
            }
        } else {
            rolling = 0;
            valid_run = 0;
        }
    }
}

/// IUPAC-aware `[u64; 5]` bit-parallel Myers semiglobal alignment (`m <= 320`), returning up to `4`
/// well-separated (`>= 16 bp`) best local-minimum `(edits, end_pos_exclusive)` placements (`<= max_edits`).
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
    // Prebuild `[u64; 5]` pattern bitmasks for each of the 16 4-bit IUPAC masks (`0..16`):
    let mut peq = [[0_u64; 5]; 16];
    for (idx, &qb) in query.iter().enumerate() {
        let qm = base_iupac_mask(qb) as usize;
        let word = idx >> 6;
        let bit = 1_u64 << (idx & 63);
        for (t_mask, peq_slot) in peq.iter_mut().enumerate().skip(1) {
            if (qm & t_mask) != 0 {
                peq_slot[word] |= bit;
            }
        }
    }

    let n_words = m.div_ceil(64);
    let last_w = n_words - 1;
    let last_bit = 1_u64 << ((m - 1) & 63);
    let mut valid_mask = [u64::MAX; 5];
    let rem = m & 63;
    if rem != 0 {
        valid_mask[last_w] = (1_u64 << rem) - 1;
    }

    let mut pv = valid_mask;
    let mut mv = [0_u64; 5];
    let mut score = m as u32;
    let mut n_cand = 0_usize;

    for (j, &tb) in target.iter().enumerate() {
        let tm = (base_iupac_mask(tb) & 0x0F) as usize;
        let eq_arr = &peq[tm];
        let mut ph_carry = 0_u64;
        let mut mh_carry = 0_u64;
        let mut add_carry = false;

        for w in 0..n_words {
            let eq = eq_arr[w];
            let p = pv[w];
            let m_v = mv[w];

            let xv = eq | m_v;
            let a = eq & p;
            let (sum1, c1) = a.overflowing_add(p);
            let (sum2, c2) = sum1.overflowing_add(u64::from(add_carry));
            add_carry = c1 || c2;

            let xh = (sum2 ^ p) | eq;
            let ph = (m_v | !(xh | p)) & valid_mask[w];
            let mh = p & xh;

            if w == last_w {
                if (ph & last_bit) != 0 {
                    score += 1;
                } else if (mh & last_bit) != 0 {
                    score -= 1;
                }
            }

            let next_ph_carry = ph >> 63;
            let next_mh_carry = mh >> 63;
            let ph_s = (ph << 1) | ph_carry;
            let mh_s = (mh << 1) | mh_carry;
            ph_carry = next_ph_carry;
            mh_carry = next_mh_carry;

            mv[w] = (ph_s & xv) & valid_mask[w];
            pv[w] = (mh_s | !(xv | ph_s)) & valid_mask[w];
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
                    // Replace worst in `out`:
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
fn myers_iupac_semiglobal_best(
    query: &[u8],
    target: &[u8],
    max_edits: u32,
) -> Option<(u32, usize)> {
    let mut buf = [(0_u32, 0_usize); 4];
    let n = myers_iupac_semiglobal_top4(query, target, max_edits, &mut buf);
    if n > 0 {
        Some(buf[0])
    } else {
        None
    }
}

#[inline]
fn revcomp_bytes(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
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
    let pool = shared_rayon_pool(num_threads)?;
    let results: Vec<(Option<RescuedPatchCandidate>, bool)> = pool.install(|| {
        pairs
            .par_iter()
            .map(|(qname, r1, r2, s0_as_opt)| {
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

                let r1_rc = revcomp_bytes(r1);
                let r2_rc = revcomp_bytes(r2);

                let mut seeds = Vec::with_capacity(32);
                // Track orientation bitmask per candidate cluster: `0b01` = `(r1 fwd, r2_rc fwd)`, `0b10` = `(r2 fwd, r1_rc fwd)`:
                let mut cand_clusters: FxHashMap<u32, u8> = FxHashMap::default();
                for (orient_bit, s) in [
                    (0b01_u8, r1.as_slice()),
                    (0b01_u8, r2_rc.as_slice()),
                    (0b10_u8, r2.as_slice()),
                    (0b10_u8, r1_rc.as_slice()),
                ] {
                    extract_acgt_syncmers(s, &mut seeds);
                    for &k32 in &seeds {
                        for post in index.lookup_postings(k32) {
                            let cl = index.contigs[post.contig_id as usize].cluster_index;
                            *cand_clusters.entry(cl).or_insert(0) |= orient_bit;
                        }
                    }
                }
                if cand_clusters.is_empty() {
                    return (None, false);
                }

                // Best `(edits, span, chrom, m1_p0, m1_d, m2_p0, m2_d, r1_rev)` per cluster:
                let mut best_by_cl: Vec<(u32, u32, usize, RescuedPatchCandidate)> = Vec::new();

                let mut sorted_cls: Vec<(u32, u8)> = cand_clusters.into_iter().collect();
                sorted_cls.sort_unstable_by_key(|x| x.0);

                for (cl_idx, orient_mask) in sorted_cls {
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
                        let sub_seq = &c.seq[sub_lo..sub_hi];
                        let cur_best_e = best_cl.as_ref().map_or(max_pair_edits, |b| b.0);

                        // Test only orientations that had >=1 closed-syncmer hit in `cl_idx`:
                        for (bit_req, r1_is_fwd, q_f, q_r) in [
                            (0b01_u8, true, r1.as_slice(), r2_rc.as_slice()),
                            (0b10_u8, false, r2.as_slice(), r1_rc.as_slice()),
                        ] {
                            if (orient_mask & bit_req) == 0 {
                                continue;
                            }
                            let eff_pair_max = cur_best_e.min(max_pair_edits);
                            let mut fwd_cands = [(0_u32, 0_usize); 4];
                            let n_fwd = myers_iupac_semiglobal_top4(
                                q_f,
                                sub_seq,
                                eff_pair_max.min(max_mate_edits),
                                &mut fwd_cands,
                            );
                            for &(e_f, rel_end_f) in &fwd_cands[..n_fwd] {
                                if e_f > eff_pair_max {
                                    continue;
                                }
                                let rel_start_f = rel_end_f.saturating_sub(q_f.len());
                                let r_win_hi = (rel_start_f + 1080).min(sub_seq.len());
                                if r_win_hi <= rel_start_f + 25 {
                                    continue;
                                }
                                let rem_budget = eff_pair_max - e_f;
                                let Some((e_r, r_win_end)) = myers_iupac_semiglobal_best(
                                    q_r,
                                    &sub_seq[rel_start_f..r_win_hi],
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
                                let start_r = end_r.saturating_sub(q_r.len());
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
                                if best_cl.as_ref().is_none_or(|b| (tot_e, span) < (b.0, b.1)) {
                                    best_cl = Some((tot_e, span, cand));
                                }
                            }
                        }
                    }
                    if let Some((te, sp, rcand)) = best_cl {
                        best_by_cl.push((cl_idx, te, sp, rcand));
                    }
                }

                if best_by_cl.is_empty() {
                    return (None, false);
                }
                if best_by_cl.len() == 1 {
                    return (Some(best_by_cl.into_iter().next().unwrap().3), false);
                }
                best_by_cl.sort_by_key(|x| (x.1, x.2, x.0));
                if best_by_cl[0].1 < best_by_cl[1].1 {
                    (Some(best_by_cl.into_iter().next().unwrap().3), false)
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
}
