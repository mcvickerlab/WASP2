#![forbid(unsafe_code)]
//! Stage 9B.1 (`V7a`): Zero-Subprocess Spaced Exact-Block Paired-Anchor Repeat Competitor Certificate.
//!
//! Mathematical guarantees (`Theorem 2.1'` + `Theorem 2.4'`, `ln(100)` threshold strictly unchanged):
//! 1. **Symmetric Multi-Query Enforcement**: A fragment flagged `mapper_search_incomplete` is
//!    certified **only if** the observed fragment `Q_obs`, **every** credible counterfactual
//!    query `Q_cf(b)`, and (under `shared-footprint`) **every** reduced-state query `Q_red(b)`
//!    each independently possesses at least one mate `R_a` containing `m_disj >= g_req >= 3`
//!    pairwise-disjoint `16-bp` exact `ACGT` blocks with genome-wide (`+/-` strand + `1..=5`
//!    `'N'`/IUPAC-compatible) multiplicity `<= 64`, where `g_req` satisfies:
//!    `viterbi_mate_upper_bound(qual_a, g_req) + viterbi_mate_upper_bound(qual_b, 0) < s_req - ln(100) - 1e-6`.
//! 2. **Non-`ACGT` / `'N'`-Flank Exactness**: Any `16-bp` reference window with `>= 6` `'N'`s
//!    incurs `>= 6 * (ln(0.36904) - ln(0.25)) = 2.3367 > 2.302585` nats even at `Q = 2`, whereas
//!    all `16-bp` reference windows with `1..=5` `'N'`/IUPAC bases are expanded exactly across
//!    `base_iupac_mask` so `'N'`-flanked paralogs are never missed while centromeric `NNNN...`
//!    gaps never inflate hit counts.
//! 3. **`Theorem 2.4'` Split / Cis-Retrocopy Guard**: Any fragment carrying `SA:Z:` chimeric or
//!    discordant split evidence (`has_split_or_discordant_evidence == true`) fails closed immediately;
//!    co-occurring `< 50 kb` same-contig block hits emit stitched junction decoy windows alongside
//!    all `±(1050 + |R_a|)` padded windows; any fragment exceeding `256` merged extra windows
//!    fails closed rather than truncating.

use pyo3::exceptions::{PyIOError, PyPermissionError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use smallvec::SmallVec;
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use crate::active_dag::build_active_dag_compressed_pairs;
use crate::combinatorics_cli::{
    active_bounds_for_focal, construct_2a_twin5p_with_cfg, construct_2b_shared_footprint_with_cfg,
    infer_fragment_orientation_on_cluster, logsumexp_weighted, parse_single_cluster_dict, revcomp,
    shared_rayon_pool, CliClusterSpec, CliIndelConstructor,
};
use crate::competitor_filter::{get_or_open_safe_fasta, SafeIndexedFasta};
use crate::fast_kernels::{
    base_iupac_mask, free_end_viterbi_fr_pair_score_pruned,
    free_end_viterbi_fr_pair_score_pruned_cached, iupac_union_byte, viterbi_mate_upper_bound,
    FragmentMateSliceCache,
};
use crate::stage8_ablations::Stage8EngineConfig;

const BLOCK_LEN: usize = 16;
const MAX_BLOCK_GENOME_OCC: u32 = 64;
const MIN_DISJOINT_BLOCKS: usize = 3;
const MAX_DISJOINT_BLOCKS_SEARCH: usize = 8;
const MAX_PAIR_SPAN_PAD_BP: usize = 2000;
const MAX_CIS_RETROCOPY_SPAN_BP: usize = 50_000;
const MAX_EXTRA_DECOY_WINDOWS: usize = 256;
const FASTA_SCAN_CHUNK_BP: usize = 4 * 1024 * 1024;
const BLOOM_BITS_LOG2: usize = 25; // 33,554,432 bits = 4 MiB (fits in L2/SLC cache)
const BLOOM_WORDS: usize = (1usize << BLOOM_BITS_LOG2) / 64;

const LN_100: f64 = 4.605_170_185_988_092;
const LN_1000: f64 = 6.907_755_278_982_137;
const SAFETY_EPS_NATS: f64 = 1.0e-6;

#[derive(Clone, Debug)]
pub struct RepeatCertFragInput {
    #[allow(dead_code)]
    pub qname: String,
    pub r1_seq: Vec<u8>,
    pub r1_qual: Vec<u8>,
    pub r2_seq: Vec<u8>,
    pub r2_qual: Vec<u8>,
    pub cycle_len: usize,
    pub has_split_or_discordant_evidence: bool,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct RepeatCertBatchStats {
    pub total_requests: usize,
    pub unique_queries_evaluated: usize,
    pub unique_canonical_16mers: usize,
    pub certified_count: usize,
    pub rejected_split_guard: usize,
    pub rejected_unconstructable_or_unplaceable: usize,
    pub rejected_dual_repeat_or_window_cap: usize,
    pub total_extra_decoy_windows: usize,
    pub fasta_scan_wall_s: f64,
}

#[derive(Clone, Debug)]
struct RequiredQueryCheck {
    q_fwd: Vec<u8>,
    rv_rev: Vec<u8>,
    g_req_fwd: Option<usize>,
    g_req_rev: Option<usize>,
    g_req_dual: Option<(usize, usize)>,
}

#[inline]
fn base_to_2bit(b: u8) -> Option<u32> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

#[inline]
pub(crate) fn encode_canonical_16mer(slice16: &[u8]) -> Option<u32> {
    if slice16.len() != BLOCK_LEN {
        return None;
    }
    let mut fwd = 0_u32;
    let mut rc = 0_u32;
    for &b in slice16 {
        let code = base_to_2bit(b)?;
        fwd = (fwd << 2) | code;
        rc = (rc >> 2) | ((3 - code) << 30);
    }
    Some(fwd.min(rc))
}

#[inline]
fn bloom_bit_index(canon_kmer: u32) -> (usize, u64) {
    let h = canon_kmer
        .wrapping_mul(0x9E37_79B9)
        .rotate_left(13)
        .wrapping_mul(0x85EB_CA6B);
    let bit = (h as usize) & ((1usize << BLOOM_BITS_LOG2) - 1);
    (bit >> 6, 1_u64 << (bit & 63))
}

#[inline]
fn required_disjoint_blocks(
    qual_anchor: &[u8],
    qual_partner: &[u8],
    s_target_min: f64,
) -> Option<usize> {
    if qual_anchor.len() < BLOCK_LEN * MIN_DISJOINT_BLOCKS || !s_target_min.is_finite() {
        return None;
    }
    let ub_partner_0 = viterbi_mate_upper_bound(qual_partner, 0);
    let strict_cutoff = s_target_min - LN_100 - SAFETY_EPS_NATS;
    for g in MIN_DISJOINT_BLOCKS..=MAX_DISJOINT_BLOCKS_SEARCH {
        if qual_anchor.len() < BLOCK_LEN * g {
            break;
        }
        let ub_pair = viterbi_mate_upper_bound(qual_anchor, g) + ub_partner_0;
        if ub_pair < strict_cutoff {
            return Some(g);
        }
    }
    None
}

/// Exact dual-mate pigeonhole fallback (`gf >= 2, gr >= 2`) for short (`32..47 bp`) templates
/// where neither mate individually fits `3 * 16 = 48 bp`: any off-target window disjoint from
/// the UNION `Hits(B_fwd) ∪ Hits(B_rev)` misses all `gf` disjoint `16`-mers on `q_fwd` AND all
/// `gr` disjoint `16`-mers on `q_rev`, so its paired Viterbi score is bounded above by
/// `viterbi_mate_upper_bound(qual_fwd, gf) + viterbi_mate_upper_bound(qual_rev, gr)`.
#[inline]
fn required_dual_mate_blocks(
    qual_fwd: &[u8],
    qual_rev: &[u8],
    s_target_min: f64,
) -> Option<(usize, usize)> {
    const MIN_DUAL_BLOCKS: usize = 2;
    let max_gf = qual_fwd.len() / BLOCK_LEN;
    let max_gr = qual_rev.len() / BLOCK_LEN;
    if max_gf < MIN_DUAL_BLOCKS || max_gr < MIN_DUAL_BLOCKS || !s_target_min.is_finite() {
        return None;
    }
    let strict_cutoff = s_target_min - LN_100 - SAFETY_EPS_NATS;
    for g in MIN_DUAL_BLOCKS..=MAX_DISJOINT_BLOCKS_SEARCH {
        let gf = g.min(max_gf);
        let gr = g.min(max_gr);
        let ub_pair =
            viterbi_mate_upper_bound(qual_fwd, gf) + viterbi_mate_upper_bound(qual_rev, gr);
        if ub_pair < strict_cutoff {
            return Some((gf, gr));
        }
        if gf == max_gf && gr == max_gr {
            break;
        }
    }
    None
}

fn build_required_queries_for_request(
    cluster: &CliClusterSpec,
    frag: &RepeatCertFragInput,
    constructor: CliIndelConstructor,
    insert_qual: u8,
    cfg: &Stage8EngineConfig,
) -> Result<Vec<RequiredQueryCheck>, &'static str> {
    if frag.has_split_or_discordant_evidence {
        return Err("split_guard");
    }
    if cluster.focal_targets.is_empty() {
        return Err("unplaceable");
    }

    let (r1_is_fwd, approx_lo_h, approx_hi_h) = infer_fragment_orientation_on_cluster(
        cluster,
        &frag.r1_seq,
        &frag.r1_qual,
        &frag.r2_seq,
        &frag.r2_qual,
    );
    let r2_rc = revcomp(&frag.r2_seq);
    let mut r2_rq = frag.r2_qual.clone();
    r2_rq.reverse();
    let r1_rc = revcomp(&frag.r1_seq);
    let mut r1_rq = frag.r1_qual.clone();
    r1_rq.reverse();
    let (q_fwd, qual_fwd, q_rev, qual_rev) = if r1_is_fwd {
        (&frag.r1_seq[..], &frag.r1_qual[..], &r2_rc[..], &r2_rq[..])
    } else {
        (&frag.r2_seq[..], &frag.r2_qual[..], &r1_rc[..], &r1_rq[..])
    };

    // Deduplicate `(q_fwd, qual_fwd, q_rev, qual_rev) -> min_s_target`:
    let mut min_score_by_query: FxHashMap<(Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>), f64> =
        FxHashMap::default();
    let mut obs_score_cache: FxHashMap<Vec<u8>, f64> = FxHashMap::default();
    let mut mate_slice_cache = FragmentMateSliceCache::new();
    let mut any_finite_target = false;

    for &(focal_idx, _) in &cluster.focal_targets {
        let (sub_start0, sub_end0) =
            active_bounds_for_focal(cluster, focal_idx, approx_lo_h, approx_hi_h);
        let (_, bg_pairs) = build_active_dag_compressed_pairs(
            &cluster.full_reference,
            cluster.window_start0,
            sub_start0,
            sub_end0,
            &cluster.sites,
            focal_idx,
            iupac_union_byte,
        );

        let mut pair_scores = Vec::with_capacity(bg_pairs.len());
        let mut max_obs = f64::NEG_INFINITY;
        for p in &bg_pairs {
            let s0 = if let Some(&c) = obs_score_cache.get(p.seq_slot0.as_slice()) {
                c
            } else {
                let v = free_end_viterbi_fr_pair_score_pruned_cached(
                    q_fwd,
                    qual_fwd,
                    q_rev,
                    qual_rev,
                    &p.seq_slot0,
                    f64::NEG_INFINITY,
                    &mut mate_slice_cache,
                )
                .0;
                obs_score_cache.insert(p.seq_slot0.clone(), v);
                v
            };
            let s1 = if let Some(&c) = obs_score_cache.get(p.seq_slot1.as_slice()) {
                c
            } else {
                let v = free_end_viterbi_fr_pair_score_pruned_cached(
                    q_fwd,
                    qual_fwd,
                    q_rev,
                    qual_rev,
                    &p.seq_slot1,
                    f64::NEG_INFINITY,
                    &mut mate_slice_cache,
                )
                .0;
                obs_score_cache.insert(p.seq_slot1.clone(), v);
                v
            };
            max_obs = max_obs.max(s0).max(s1);
            pair_scores.push((s0, s1));
        }
        if !max_obs.is_finite() {
            continue;
        }
        any_finite_target = true;

        let terms0: Vec<(f64, usize)> = bg_pairs
            .iter()
            .zip(pair_scores.iter())
            .map(|(p, &(s0, _))| (s0, p.multiplicity))
            .collect();
        let terms1: Vec<(f64, usize)> = bg_pairs
            .iter()
            .zip(pair_scores.iter())
            .map(|(p, &(_, s1))| (s1, p.multiplicity))
            .collect();
        let l0 = logsumexp_weighted(&terms0);
        let l1 = logsumexp_weighted(&terms1);
        let win_slot = if l1 >= l0 { 1_u8 } else { 0_u8 };
        let max_win = pair_scores
            .iter()
            .map(|&(s0, s1)| if win_slot == 0 { s0 } else { s1 })
            .fold(f64::NEG_INFINITY, f64::max);
        if !max_win.is_finite() {
            continue;
        }

        // Union of credible background indices across Marginalized (`top-4 within LN_1000`) & RobustAgreement (`within LN_100`):
        let mut cred_ranked: Vec<(usize, f64)> = pair_scores
            .iter()
            .enumerate()
            .filter_map(|(i, &(s0, s1))| {
                let ws = if win_slot == 0 { s0 } else { s1 };
                if ws.is_finite() && ws >= max_win - LN_1000 {
                    Some((i, ws))
                } else {
                    None
                }
            })
            .collect();
        cred_ranked.sort_by(|a, b| b.1.total_cmp(&a.1));
        let mut cred_set: FxHashSet<usize> = cred_ranked.iter().take(4).map(|&(i, _)| i).collect();
        for (i, &(s0, s1)) in pair_scores.iter().enumerate() {
            if s0.max(s1) >= max_obs - LN_100 {
                let ws = if win_slot == 0 { s0 } else { s1 };
                if ws.is_finite() {
                    cred_set.insert(i);
                }
            }
        }
        if cred_set.is_empty() {
            continue;
        }

        let min_req_obs = cred_set
            .iter()
            .map(|&i| {
                if win_slot == 0 {
                    pair_scores[i].0
                } else {
                    pair_scores[i].1
                }
            })
            .fold(f64::INFINITY, f64::min);
        if !min_req_obs.is_finite() {
            return Err("unplaceable");
        }
        let obs_key = (
            q_fwd.to_vec(),
            qual_fwd.to_vec(),
            q_rev.to_vec(),
            qual_rev.to_vec(),
        );
        min_score_by_query
            .entry(obs_key)
            .and_modify(|e| *e = e.min(min_req_obs))
            .or_insert(min_req_obs);

        let mut sorted_cred: Vec<usize> = cred_set.into_iter().collect();
        sorted_cred.sort_unstable();

        for idx_b in sorted_cred {
            let p = &bg_pairs[idx_b];
            if p.seq_slot0 == p.seq_slot1 {
                continue;
            }
            let (src_hap, opp_hap) = if win_slot == 0 {
                (&p.seq_slot0[..], &p.seq_slot1[..])
            } else {
                (&p.seq_slot1[..], &p.seq_slot0[..])
            };
            match constructor {
                CliIndelConstructor::Twin5p => {
                    let Some(((cf_f, cf_fq, cf_r, cf_rq), _)) = construct_2a_twin5p_with_cfg(
                        q_fwd,
                        qual_fwd,
                        q_rev,
                        qual_rev,
                        frag.cycle_len,
                        insert_qual,
                        src_hap,
                        opp_hap,
                        cfg,
                    ) else {
                        return Err("unplaceable");
                    };
                    let (opp_sc, _) = free_end_viterbi_fr_pair_score_pruned(
                        &cf_f,
                        &cf_fq,
                        &cf_r,
                        &cf_rq,
                        opp_hap,
                        f64::NEG_INFINITY,
                    );
                    if !opp_sc.is_finite() {
                        return Err("unplaceable");
                    }
                    min_score_by_query
                        .entry((cf_f, cf_fq, cf_r, cf_rq))
                        .and_modify(|e| *e = e.min(opp_sc))
                        .or_insert(opp_sc);
                }
                CliIndelConstructor::SharedFootprint => {
                    let Some(((red_f, red_fq, red_r, red_rq), (cf_f, cf_fq, cf_r, cf_rq), _)) =
                        construct_2b_shared_footprint_with_cfg(
                            q_fwd,
                            qual_fwd,
                            q_rev,
                            qual_rev,
                            frag.cycle_len,
                            insert_qual,
                            src_hap,
                            opp_hap,
                            cfg,
                        )
                    else {
                        return Err("unplaceable");
                    };
                    let (red_src_sc, _) = free_end_viterbi_fr_pair_score_pruned(
                        &red_f,
                        &red_fq,
                        &red_r,
                        &red_rq,
                        src_hap,
                        f64::NEG_INFINITY,
                    );
                    let (opp_sc, _) = free_end_viterbi_fr_pair_score_pruned(
                        &cf_f,
                        &cf_fq,
                        &cf_r,
                        &cf_rq,
                        opp_hap,
                        f64::NEG_INFINITY,
                    );
                    if !red_src_sc.is_finite() || !opp_sc.is_finite() {
                        return Err("unplaceable");
                    }
                    min_score_by_query
                        .entry((red_f, red_fq, red_r, red_rq))
                        .and_modify(|e| *e = e.min(red_src_sc))
                        .or_insert(red_src_sc);
                    min_score_by_query
                        .entry((cf_f, cf_fq, cf_r, cf_rq))
                        .and_modify(|e| *e = e.min(opp_sc))
                        .or_insert(opp_sc);
                }
            }
        }
    }

    if !any_finite_target || min_score_by_query.is_empty() {
        return Err("unplaceable");
    }

    let mut checks = Vec::with_capacity(min_score_by_query.len());
    for ((qf, qfq, qr, qrq), s_min) in min_score_by_query {
        let g_f = required_disjoint_blocks(&qfq, &qrq, s_min);
        let g_r = required_disjoint_blocks(&qrq, &qfq, s_min);
        let g_dual = if g_f.is_none() && g_r.is_none() {
            required_dual_mate_blocks(&qfq, &qrq, s_min)
        } else {
            None
        };
        if g_f.is_none() && g_r.is_none() && g_dual.is_none() {
            return Err("dual_repeat");
        }
        checks.push(RequiredQueryCheck {
            q_fwd: qf,
            rv_rev: qr,
            g_req_fwd: g_f,
            g_req_rev: g_r,
            g_req_dual: g_dual,
        });
    }
    Ok(checks)
}

fn expand_ambig_window_canon_16mers(w16: &[u8], bloom: &[u64], out_set: &mut SmallVec<[u32; 64]>) {
    out_set.clear();
    let mut masks = [0_u8; BLOCK_LEN];
    let mut n_ambig = 0usize;
    for (i, &b) in w16.iter().enumerate() {
        let m = base_iupac_mask(b);
        if m == 0 {
            return;
        }
        if m.count_ones() > 1 {
            n_ambig += 1;
            if n_ambig > 5 {
                // >= 6 ambiguous bases in 16 bp provably incurs >= 2.3367 > 2.302585 nats even at Q=2!
                return;
            }
        }
        masks[i] = m;
    }
    if n_ambig == 0 {
        return;
    }

    fn dfs(
        pos: usize,
        fwd: u32,
        rc: u32,
        masks: &[u8; BLOCK_LEN],
        bloom: &[u64],
        out: &mut SmallVec<[u32; 64]>,
    ) {
        if pos == BLOCK_LEN {
            let canon = fwd.min(rc);
            let (wi, bit) = bloom_bit_index(canon);
            if (bloom[wi] & bit) != 0 && !out.contains(&canon) {
                out.push(canon);
            }
            return;
        }
        let m = masks[pos];
        for code in 0..4_u32 {
            if (m & (1_u8 << code)) != 0 {
                let nf = (fwd << 2) | code;
                let nr = (rc >> 2) | ((3 - code) << 30);
                dfs(pos + 1, nf, nr, masks, bloom, out);
            }
        }
    }

    dfs(0, 0, 0, &masks, bloom, out_set);
}

#[derive(Clone, Debug)]
struct KmerScanSlot {
    count: u32,
    hits: SmallVec<[(u32, u32); 4]>,
}

impl Default for KmerScanSlot {
    fn default() -> Self {
        Self {
            count: 0,
            hits: SmallVec::new(),
        }
    }
}

const PACKED_SIDECAR_MAGIC: &[u8; 8] = b"W2V72B01";
const MIN_REF_BP_FOR_AUTO_DISK_SIDECAR: usize = 16_000_000;
const BUILD_REF_CHUNK_BP: usize = 16 * 1024 * 1024;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct RefIdentity {
    dev: u64,
    ino: u64,
    size: u64,
    mtime_ns: i64,
    sampled_hash: u64,
}

#[derive(Clone, Debug)]
struct AcgtRun {
    c_idx: u32,
    start0: u32,
    len_bp: u32,
    words: Vec<u64>,
}

#[derive(Clone, Debug)]
struct PackedRefIndex {
    ident: RefIdentity,
    contigs: Vec<(String, usize)>,
    acgt_runs: Vec<AcgtRun>,
    ambig_windows: Vec<(u32, u32, [u8; BLOCK_LEN])>,
}

static PACKED_REF_MEM_CACHE: OnceLock<Mutex<Option<(RefIdentity, Arc<PackedRefIndex>)>>> =
    OnceLock::new();

fn compute_ref_identity(
    fa: &SafeIndexedFasta,
    contigs: &[(String, usize)],
) -> io::Result<RefIdentity> {
    let (dev, ino, size, mtime_ns) = fa.file_identity()?;
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let fnv_mix = |acc: &mut u64, bytes: &[u8]| {
        for &b in bytes {
            *acc ^= b as u64;
            *acc = acc.wrapping_mul(0x0100_0000_01b3);
        }
    };
    for (name, len) in contigs {
        fnv_mix(&mut h, name.as_bytes());
        fnv_mix(&mut h, &(*len as u64).to_le_bytes());
        let sample_w = 64usize.min(*len);
        if sample_w > 0 {
            let b_head = fa.fetch_upper(name, 0, sample_w)?;
            fnv_mix(&mut h, &b_head);
            if *len > sample_w * 2 {
                let mid = (*len / 2).saturating_sub(sample_w / 2);
                let b_mid = fa.fetch_upper(name, mid, (mid + sample_w).min(*len))?;
                fnv_mix(&mut h, &b_mid);
            }
            if *len > sample_w {
                let b_tail = fa.fetch_upper(name, len - sample_w, *len)?;
                fnv_mix(&mut h, &b_tail);
            }
        }
    }
    Ok(RefIdentity {
        dev,
        ino,
        size,
        mtime_ns,
        sampled_hash: h,
    })
}

fn resolve_v7a_cache_dir(total_ref_bp: usize) -> Option<PathBuf> {
    let force_disk = std::env::var("WASP2_V7A_FORCE_DISK_SIDECAR")
        .ok()
        .is_some_and(|v| v == "1");
    match std::env::var("WASP2_V7A_CACHE_DIR") {
        Ok(raw) => {
            let trimmed = raw.trim();
            if trimmed.is_empty() || trimmed == "0" {
                None
            } else if total_ref_bp >= MIN_REF_BP_FOR_AUTO_DISK_SIDECAR || force_disk {
                Some(PathBuf::from(trimmed))
            } else {
                None
            }
        }
        Err(_) => {
            if total_ref_bp >= MIN_REF_BP_FOR_AUTO_DISK_SIDECAR || force_disk {
                Some(std::env::temp_dir().join("wasp2_v7a_ref_cache_v1"))
            } else {
                None
            }
        }
    }
}

fn build_packed_ref_index(
    fa: &SafeIndexedFasta,
    contigs: &[(String, usize)],
    ident: RefIdentity,
    pool: &rayon::ThreadPool,
) -> io::Result<PackedRefIndex> {
    let per_contig: io::Result<Vec<(Vec<AcgtRun>, Vec<(u32, u32, [u8; BLOCK_LEN])>)>> = pool
        .install(|| {
            contigs
                .par_iter()
                .enumerate()
                .map(|(c_idx_usize, (c_name, c_len))| {
                    let c_idx = c_idx_usize as u32;
                    let mut runs: Vec<AcgtRun> = Vec::new();
                    let mut ambigs: Vec<(u32, u32, [u8; BLOCK_LEN])> = Vec::new();
                    let mut cur_start0 = 0usize;
                    let mut cur_len = 0usize;
                    let mut cur_words: Vec<u64> = Vec::new();
                    let mut tail15: Vec<u8> = Vec::with_capacity(BLOCK_LEN - 1);

                    let mut pos0 = 0usize;
                    while pos0 < *c_len {
                        let hi = (pos0 + BUILD_REF_CHUNK_BP).min(*c_len);
                        let chunk = fa.fetch_upper(c_name, pos0, hi)?;

                        // 1) Stream maximal pure-ACGT runs (`>= 16 bp`):
                        for (i, &b) in chunk.iter().enumerate() {
                            if let Some(code) = base_to_2bit(b) {
                                if cur_len == 0 {
                                    cur_start0 = pos0 + i;
                                }
                                if (cur_len & 31) == 0 {
                                    cur_words.push(0_u64);
                                }
                                let last = cur_words.len() - 1;
                                cur_words[last] |= (code as u64) << ((cur_len & 31) << 1);
                                cur_len += 1;
                            } else {
                                if cur_len >= BLOCK_LEN {
                                    runs.push(AcgtRun {
                                        c_idx,
                                        start0: cur_start0 as u32,
                                        len_bp: cur_len as u32,
                                        words: std::mem::take(&mut cur_words),
                                    });
                                } else {
                                    cur_words.clear();
                                }
                                cur_len = 0;
                            }
                        }

                        // 2) Stream `1..=5` non-ACGT ambiguity 16-bp windows across chunk boundaries:
                        let base_p0 = pos0 - tail15.len();
                        let mut joined = Vec::with_capacity(tail15.len() + chunk.len());
                        joined.extend_from_slice(&tail15);
                        joined.extend_from_slice(&chunk);
                        if joined.len() >= BLOCK_LEN {
                            let mut acgt_run = 0usize;
                            for (idx, &b) in joined.iter().enumerate() {
                                if base_to_2bit(b).is_some() {
                                    acgt_run += 1;
                                } else {
                                    acgt_run = 0;
                                }
                                if idx + 1 >= BLOCK_LEN && acgt_run < BLOCK_LEN {
                                    let s_i = idx + 1 - BLOCK_LEN;
                                    let w16 = &joined[s_i..s_i + BLOCK_LEN];
                                    let mut n_amb = 0usize;
                                    let mut valid = true;
                                    for &wb in w16 {
                                        let m = base_iupac_mask(wb);
                                        if m == 0 {
                                            valid = false;
                                            break;
                                        }
                                        if m.count_ones() > 1 {
                                            n_amb += 1;
                                            if n_amb > 5 {
                                                valid = false;
                                                break;
                                            }
                                        }
                                    }
                                    if valid && (1..=5).contains(&n_amb) {
                                        let mut arr = [0_u8; BLOCK_LEN];
                                        arr.copy_from_slice(w16);
                                        ambigs.push((c_idx, (base_p0 + s_i) as u32, arr));
                                    }
                                }
                            }
                            tail15.clear();
                            tail15.extend_from_slice(&joined[joined.len() - (BLOCK_LEN - 1)..]);
                        } else {
                            tail15 = joined;
                        }

                        pos0 = hi;
                    }
                    if cur_len >= BLOCK_LEN {
                        runs.push(AcgtRun {
                            c_idx,
                            start0: cur_start0 as u32,
                            len_bp: cur_len as u32,
                            words: cur_words,
                        });
                    }
                    Ok((runs, ambigs))
                })
                .collect()
        });

    let mut acgt_runs = Vec::new();
    let mut ambig_windows = Vec::new();
    for (r, a) in per_contig? {
        acgt_runs.extend(r);
        ambig_windows.extend(a);
    }
    Ok(PackedRefIndex {
        ident,
        contigs: contigs.to_vec(),
        acgt_runs,
        ambig_windows,
    })
}

fn write_packed_sidecar_atomic(idx: &PackedRefIndex, sidecar_path: &Path) -> io::Result<()> {
    let Some(parent) = sidecar_path.parent() else {
        return Ok(());
    };
    fs::create_dir_all(parent)?;
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_nanos())
        .unwrap_or(0);
    let tmp_path = parent.join(format!(".tmp_w2v7_{}_{}.bin", std::process::id(), nanos));

    let write_res = (|| -> io::Result<()> {
        let f = File::create(&tmp_path)?;
        let mut w = BufWriter::with_capacity(8 * 1024 * 1024, f);
        w.write_all(PACKED_SIDECAR_MAGIC)?;
        w.write_all(&idx.ident.dev.to_le_bytes())?;
        w.write_all(&idx.ident.ino.to_le_bytes())?;
        w.write_all(&idx.ident.size.to_le_bytes())?;
        w.write_all(&idx.ident.mtime_ns.to_le_bytes())?;
        w.write_all(&idx.ident.sampled_hash.to_le_bytes())?;

        w.write_all(&(idx.contigs.len() as u32).to_le_bytes())?;
        for (name, len) in &idx.contigs {
            let nb = name.as_bytes();
            w.write_all(&(nb.len() as u32).to_le_bytes())?;
            w.write_all(nb)?;
            w.write_all(&(*len as u64).to_le_bytes())?;
        }

        w.write_all(&(idx.acgt_runs.len() as u32).to_le_bytes())?;
        let mut total_words = 0_u64;
        let mut chunk_buf = [0_u8; 8192];
        for run in &idx.acgt_runs {
            w.write_all(&run.c_idx.to_le_bytes())?;
            w.write_all(&run.start0.to_le_bytes())?;
            w.write_all(&run.len_bp.to_le_bytes())?;
            w.write_all(&(run.words.len() as u32).to_le_bytes())?;
            total_words = total_words.wrapping_add(run.words.len() as u64);
            let mut wi = 0usize;
            while wi < run.words.len() {
                let take = (run.words.len() - wi).min(1024);
                for k in 0..take {
                    chunk_buf[k * 8..(k + 1) * 8].copy_from_slice(&run.words[wi + k].to_le_bytes());
                }
                w.write_all(&chunk_buf[..take * 8])?;
                wi += take;
            }
        }

        w.write_all(&(idx.ambig_windows.len() as u32).to_le_bytes())?;
        for &(c_idx, p0, ref raw16) in &idx.ambig_windows {
            w.write_all(&c_idx.to_le_bytes())?;
            w.write_all(&p0.to_le_bytes())?;
            w.write_all(raw16)?;
        }

        let trailer = idx
            .ident
            .sampled_hash
            .wrapping_add(total_words.wrapping_mul(0x9E37_79B9_7F4A_7C15))
            ^ ((idx.acgt_runs.len() as u64) << 32)
            ^ (idx.ambig_windows.len() as u64);
        w.write_all(&trailer.to_le_bytes())?;
        w.flush()?;
        Ok(())
    })();

    if let Err(e) = write_res {
        let _ = fs::remove_file(&tmp_path);
        return Err(e);
    }
    if let Err(e) = fs::rename(&tmp_path, sidecar_path) {
        let _ = fs::remove_file(&tmp_path);
        return Err(e);
    }
    Ok(())
}

fn read_packed_sidecar(
    sidecar_path: &Path,
    expected_ident: RefIdentity,
    expected_contigs: &[(String, usize)],
) -> io::Result<PackedRefIndex> {
    let f = File::open(sidecar_path)?;
    let mut r = BufReader::with_capacity(8 * 1024 * 1024, f);
    let read_u32 = |rd: &mut BufReader<File>| -> io::Result<u32> {
        let mut b = [0_u8; 4];
        rd.read_exact(&mut b)?;
        Ok(u32::from_le_bytes(b))
    };
    let read_u64 = |rd: &mut BufReader<File>| -> io::Result<u64> {
        let mut b = [0_u8; 8];
        rd.read_exact(&mut b)?;
        Ok(u64::from_le_bytes(b))
    };
    let read_i64 = |rd: &mut BufReader<File>| -> io::Result<i64> {
        let mut b = [0_u8; 8];
        rd.read_exact(&mut b)?;
        Ok(i64::from_le_bytes(b))
    };

    let mut magic = [0_u8; 8];
    r.read_exact(&mut magic)?;
    if &magic != PACKED_SIDECAR_MAGIC {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "bad magic"));
    }
    let ident = RefIdentity {
        dev: read_u64(&mut r)?,
        ino: read_u64(&mut r)?,
        size: read_u64(&mut r)?,
        mtime_ns: read_i64(&mut r)?,
        sampled_hash: read_u64(&mut r)?,
    };
    if ident != expected_ident {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "stale identity"));
    }

    let n_contigs = read_u32(&mut r)? as usize;
    if n_contigs != expected_contigs.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "contig count mismatch",
        ));
    }
    for (exp_name, exp_len) in expected_contigs {
        let nlen = read_u32(&mut r)? as usize;
        if nlen != exp_name.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "contig name len mismatch",
            ));
        }
        let mut nb = vec![0_u8; nlen];
        r.read_exact(&mut nb)?;
        let clen = read_u64(&mut r)? as usize;
        if nb != exp_name.as_bytes() || clen != *exp_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "contig metadata mismatch",
            ));
        }
    }

    let n_runs = read_u32(&mut r)? as usize;
    let mut acgt_runs = Vec::with_capacity(n_runs);
    let mut total_words = 0_u64;
    let mut chunk_buf = [0_u8; 8192];
    for _ in 0..n_runs {
        let c_idx = read_u32(&mut r)?;
        let start0 = read_u32(&mut r)?;
        let len_bp = read_u32(&mut r)?;
        let n_words = read_u32(&mut r)? as usize;
        if n_words != (len_bp as usize).div_ceil(32) || (c_idx as usize) >= n_contigs {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "corrupt run header",
            ));
        }
        total_words = total_words.wrapping_add(n_words as u64);
        let mut words = vec![0_u64; n_words];
        let mut wi = 0usize;
        while wi < n_words {
            let take = (n_words - wi).min(1024);
            r.read_exact(&mut chunk_buf[..take * 8])?;
            for k in 0..take {
                let mut wb = [0_u8; 8];
                wb.copy_from_slice(&chunk_buf[k * 8..(k + 1) * 8]);
                words[wi + k] = u64::from_le_bytes(wb);
            }
            wi += take;
        }
        acgt_runs.push(AcgtRun {
            c_idx,
            start0,
            len_bp,
            words,
        });
    }

    let n_ambig = read_u32(&mut r)? as usize;
    let mut ambig_windows = Vec::with_capacity(n_ambig);
    for _ in 0..n_ambig {
        let c_idx = read_u32(&mut r)?;
        let p0 = read_u32(&mut r)?;
        let mut raw16 = [0_u8; BLOCK_LEN];
        r.read_exact(&mut raw16)?;
        ambig_windows.push((c_idx, p0, raw16));
    }

    let trailer = read_u64(&mut r)?;
    let expected_trailer = ident
        .sampled_hash
        .wrapping_add(total_words.wrapping_mul(0x9E37_79B9_7F4A_7C15))
        ^ ((acgt_runs.len() as u64) << 32)
        ^ (ambig_windows.len() as u64);
    if trailer != expected_trailer {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "trailer checksum mismatch",
        ));
    }
    let mut eof_probe = [0_u8; 1];
    if r.read(&mut eof_probe)? != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "trailing garbage after trailer",
        ));
    }

    Ok(PackedRefIndex {
        ident,
        contigs: expected_contigs.to_vec(),
        acgt_runs,
        ambig_windows,
    })
}

fn get_or_build_packed_ref_index(
    fa: &SafeIndexedFasta,
    contigs: &[(String, usize)],
    pool: &rayon::ThreadPool,
    cache_dir_override: Option<Option<&Path>>,
) -> io::Result<Option<Arc<PackedRefIndex>>> {
    let total_bp: usize = contigs.iter().map(|(_, l)| *l).sum();
    let disk_dir_opt: Option<PathBuf> = match cache_dir_override {
        Some(None) => return Ok(None),
        Some(Some(p)) => Some(p.to_path_buf()),
        None => {
            if std::env::var("WASP2_V7A_CACHE_DIR")
                .ok()
                .is_some_and(|v| v.trim().is_empty() || v.trim() == "0")
            {
                return Ok(None);
            }
            resolve_v7a_cache_dir(total_bp)
        }
    };
    let ident = compute_ref_identity(fa, contigs)?;
    let mem_lock = PACKED_REF_MEM_CACHE.get_or_init(|| Mutex::new(None));
    if cache_dir_override.is_none() {
        if let Ok(guard) = mem_lock.lock() {
            if let Some((cached_id, ref arc_idx)) = *guard {
                if cached_id == ident {
                    return Ok(Some(Arc::clone(arc_idx)));
                }
            }
        }
    }

    if let Some(ref dir) = disk_dir_opt {
        let sidecar_path = dir.join(format!(
            "wasp2_v7a_2bit_{}_{}_{}_{:016x}.bin",
            ident.dev, ident.ino, ident.size, ident.sampled_hash
        ));
        if sidecar_path.is_file() {
            if let Ok(loaded) = read_packed_sidecar(&sidecar_path, ident, contigs) {
                let arc_idx = Arc::new(loaded);
                if let Ok(mut guard) = mem_lock.lock() {
                    *guard = Some((ident, Arc::clone(&arc_idx)));
                }
                return Ok(Some(arc_idx));
            }
        }
        let built = build_packed_ref_index(fa, contigs, ident, pool)?;
        let _ = write_packed_sidecar_atomic(&built, &sidecar_path);
        let arc_idx = Arc::new(built);
        if let Ok(mut guard) = mem_lock.lock() {
            *guard = Some((ident, Arc::clone(&arc_idx)));
        }
        return Ok(Some(arc_idx));
    }

    // Small FASTA without disk sidecar: return `None` to run direct `SafeIndexedFasta` chunk scan
    Ok(None)
}

/// Core pure-Rust batch repeat-completion engine (`V7a`), callable directly from Rust unit/fuzz
/// tests (`V7`) as well as Python (`certify_repeat_incomplete_batch_py`).
#[allow(dead_code)]
pub fn certify_repeat_incomplete_batch(
    fa: &SafeIndexedFasta,
    requests: &[(CliClusterSpec, RepeatCertFragInput, CliIndelConstructor)],
    insert_qual: u8,
    num_threads: usize,
) -> io::Result<(Vec<(bool, Vec<Vec<u8>>)>, RepeatCertBatchStats)> {
    certify_repeat_incomplete_batch_with_config(
        fa,
        requests,
        insert_qual,
        num_threads,
        &Stage8EngineConfig::default(),
    )
}

pub fn certify_repeat_incomplete_batch_with_config(
    fa: &SafeIndexedFasta,
    requests: &[(CliClusterSpec, RepeatCertFragInput, CliIndelConstructor)],
    insert_qual: u8,
    num_threads: usize,
    cfg: &Stage8EngineConfig,
) -> io::Result<(Vec<(bool, Vec<Vec<u8>>)>, RepeatCertBatchStats)> {
    certify_repeat_incomplete_batch_inner(fa, requests, insert_qual, num_threads, cfg, None)
}

fn certify_repeat_incomplete_batch_inner(
    fa: &SafeIndexedFasta,
    requests: &[(CliClusterSpec, RepeatCertFragInput, CliIndelConstructor)],
    insert_qual: u8,
    num_threads: usize,
    cfg: &Stage8EngineConfig,
    cache_dir_override: Option<Option<&Path>>,
) -> io::Result<(Vec<(bool, Vec<Vec<u8>>)>, RepeatCertBatchStats)> {
    let mut stats = RepeatCertBatchStats {
        total_requests: requests.len(),
        ..RepeatCertBatchStats::default()
    };
    if requests.is_empty() {
        return Ok((Vec::new(), stats));
    }

    let pool = shared_rayon_pool(num_threads.clamp(1, 16))
        .map_err(|e| io::Error::other(format!("Rayon pool init failed: {e}")))?;

    // Step 1: Build required query checks across all requests in parallel:
    let req_checks: Vec<Result<Vec<RequiredQueryCheck>, &'static str>> = pool.install(|| {
        requests
            .par_iter()
            .map(|(cl, fr, ctor)| {
                build_required_queries_for_request(cl, fr, *ctor, insert_qual, cfg)
            })
            .collect()
    });

    // Step 2: Intern all canonical 16-mers from candidate anchor mates:
    let mut kmer_to_id: FxHashMap<u32, u32> = FxHashMap::default();
    let mut bloom = vec![0_u64; BLOOM_WORDS];
    let mut uniq_queries_set: FxHashSet<(Vec<u8>, Vec<u8>)> = FxHashSet::default();

    for res in &req_checks {
        let Ok(checks) = res else {
            continue;
        };
        for chk in checks {
            uniq_queries_set.insert((chk.q_fwd.clone(), chk.rv_rev.clone()));
            if (chk.g_req_fwd.is_some() || chk.g_req_dual.is_some()) && chk.q_fwd.len() >= BLOCK_LEN
            {
                for w in chk.q_fwd.windows(BLOCK_LEN) {
                    if let Some(canon) = encode_canonical_16mer(w) {
                        let next_id = kmer_to_id.len() as u32;
                        kmer_to_id.entry(canon).or_insert_with(|| {
                            let (wi, bit) = bloom_bit_index(canon);
                            bloom[wi] |= bit;
                            next_id
                        });
                    }
                }
            }
            if (chk.g_req_rev.is_some() || chk.g_req_dual.is_some())
                && chk.rv_rev.len() >= BLOCK_LEN
            {
                for w in chk.rv_rev.windows(BLOCK_LEN) {
                    if let Some(canon) = encode_canonical_16mer(w) {
                        let next_id = kmer_to_id.len() as u32;
                        kmer_to_id.entry(canon).or_insert_with(|| {
                            let (wi, bit) = bloom_bit_index(canon);
                            bloom[wi] |= bit;
                            next_id
                        });
                    }
                }
            }
        }
    }

    stats.unique_queries_evaluated = uniq_queries_set.len();
    stats.unique_canonical_16mers = kmer_to_id.len();

    let mut contigs: Vec<(String, usize)> = fa
        .contig_lengths()
        .iter()
        .filter_map(|(k, &v)| {
            if v >= BLOCK_LEN as i64 {
                Some((k.clone(), v as usize))
            } else {
                None
            }
        })
        .collect();
    contigs.sort_by(|a, b| a.0.cmp(&b.0));

    let n_kmers = kmer_to_id.len();
    let mut global_slots: Vec<KmerScanSlot> = vec![KmerScanSlot::default(); n_kmers];

    // Step 3: Parallel reference scan (via `0`-ULP `PackedRefIndex` 2-bit + ambig-window sidecar when
    // enabled/cached, or direct `SafeIndexedFasta` scan when `WASP2_V7A_CACHE_DIR=0` or small FASTA):
    if n_kmers > 0 && !contigs.is_empty() {
        let t_scan = Instant::now();
        let per_task_hits: Vec<Vec<(u32, u32, u32)>> = if let Some(packed) =
            get_or_build_packed_ref_index(fa, &contigs, pool, cache_dir_override)?
        {
            let mut run_tasks: Vec<(usize, usize, usize)> = Vec::new();
            for (r_idx, run) in packed.acgt_runs.iter().enumerate() {
                let max_start_excl = (run.len_bp as usize) - BLOCK_LEN + 1;
                let mut t_lo = 0usize;
                while t_lo < max_start_excl {
                    let t_hi = (t_lo + FASTA_SCAN_CHUNK_BP).min(max_start_excl);
                    run_tasks.push((r_idx, t_lo, t_hi));
                    t_lo = t_hi;
                }
            }
            let mut chunks: Vec<Vec<(u32, u32, u32)>> = pool.install(|| {
                run_tasks
                    .par_iter()
                    .map(|&(r_idx, t_lo, t_hi)| {
                        let run = &packed.acgt_runs[r_idx];
                        let end_base_excl = t_hi + BLOCK_LEN - 1;
                        let mut local_hits: Vec<(u32, u32, u32)> = Vec::new();
                        let mut fwd = 0_u32;
                        let mut rc = 0_u32;
                        let mut seen = 0usize;
                        for rel_b in t_lo..end_base_excl {
                            let code = ((run.words[rel_b >> 5] >> ((rel_b & 31) << 1)) & 3) as u32;
                            fwd = (fwd << 2) | code;
                            rc = (rc >> 2) | ((3 - code) << 30);
                            seen += 1;
                            if seen >= BLOCK_LEN {
                                let canon = fwd.min(rc);
                                let (wi, bit) = bloom_bit_index(canon);
                                if (bloom[wi] & bit) != 0 {
                                    if let Some(&kid) = kmer_to_id.get(&canon) {
                                        let p0 = run.start0 + (rel_b + 1 - BLOCK_LEN) as u32;
                                        local_hits.push((kid, run.c_idx, p0));
                                    }
                                }
                            }
                        }
                        local_hits
                    })
                    .collect()
            });
            if !packed.ambig_windows.is_empty() {
                let mut ambig_hits: Vec<(u32, u32, u32)> = Vec::new();
                let mut ambig_scratch: SmallVec<[u32; 64]> = SmallVec::new();
                for &(c_idx, p0, ref raw16) in &packed.ambig_windows {
                    expand_ambig_window_canon_16mers(raw16, &bloom, &mut ambig_scratch);
                    for &canon in &ambig_scratch {
                        if let Some(&kid) = kmer_to_id.get(&canon) {
                            ambig_hits.push((kid, c_idx, p0));
                        }
                    }
                }
                if !ambig_hits.is_empty() {
                    chunks.push(ambig_hits);
                }
            }
            chunks
        } else {
            let mut tasks: Vec<(u32, usize, usize)> = Vec::new();
            for (c_idx, (_c_name, c_len)) in contigs.iter().enumerate() {
                let max_start_excl = c_len - BLOCK_LEN + 1;
                let mut s_lo = 0usize;
                while s_lo < max_start_excl {
                    let s_hi = (s_lo + FASTA_SCAN_CHUNK_BP).min(max_start_excl);
                    tasks.push((c_idx as u32, s_lo, s_hi));
                    s_lo = s_hi;
                }
            }

            let raw_chunks: io::Result<Vec<Vec<(u32, u32, u32)>>> = pool.install(|| {
                tasks
                    .par_iter()
                    .map(|&(c_idx, s_lo, s_hi)| -> io::Result<Vec<(u32, u32, u32)>> {
                        let (ref c_name, c_len) = contigs[c_idx as usize];
                        let fetch_hi = (s_hi + BLOCK_LEN - 1).min(c_len);
                        let buf = fa.fetch_upper(c_name, s_lo, fetch_hi)?;
                        let n_starts = s_hi - s_lo;
                        let mut local_hits: Vec<(u32, u32, u32)> = Vec::new();
                        let mut ambig_scratch: SmallVec<[u32; 64]> = SmallVec::new();

                        let mut fwd = 0_u32;
                        let mut rc = 0_u32;
                        let mut acgt_run = 0usize;

                        for (idx, &b) in buf.iter().enumerate() {
                            if let Some(code) = base_to_2bit(b) {
                                fwd = (fwd << 2) | code;
                                rc = (rc >> 2) | ((3 - code) << 30);
                                acgt_run += 1;
                            } else {
                                acgt_run = 0;
                            }
                            if idx + 1 >= BLOCK_LEN {
                                let start_idx = idx + 1 - BLOCK_LEN;
                                if start_idx >= n_starts {
                                    break;
                                }
                                let p0 = (s_lo + start_idx) as u32;
                                if acgt_run >= BLOCK_LEN {
                                    let canon = fwd.min(rc);
                                    let (wi, bit) = bloom_bit_index(canon);
                                    if (bloom[wi] & bit) != 0 {
                                        if let Some(&kid) = kmer_to_id.get(&canon) {
                                            local_hits.push((kid, c_idx, p0));
                                        }
                                    }
                                } else {
                                    let w16 = &buf[start_idx..start_idx + BLOCK_LEN];
                                    expand_ambig_window_canon_16mers(
                                        w16,
                                        &bloom,
                                        &mut ambig_scratch,
                                    );
                                    for &canon in &ambig_scratch {
                                        if let Some(&kid) = kmer_to_id.get(&canon) {
                                            local_hits.push((kid, c_idx, p0));
                                        }
                                    }
                                }
                            }
                        }
                        Ok(local_hits)
                    })
                    .collect()
            });
            raw_chunks?
        };

        for chunk_vec in per_task_hits {
            for (kid, c_idx, p0) in chunk_vec {
                let slot = &mut global_slots[kid as usize];
                slot.count = slot.count.saturating_add(1);
                if slot.count <= MAX_BLOCK_GENOME_OCC {
                    slot.hits.push((c_idx, p0));
                } else if !slot.hits.is_empty() {
                    slot.hits.clear();
                }
            }
        }
        stats.fasta_scan_wall_s = t_scan.elapsed().as_secs_f64();
    }

    // Helper: select optimal disjoint low-copy blocks for one mate `seq`:
    let certify_mate = |seq: &[u8], g_req: usize| -> Option<(usize, Vec<(usize, u32, u32)>)> {
        if seq.len() < g_req * BLOCK_LEN {
            return None;
        }
        let mut selected_ids: SmallVec<[u32; 8]> = SmallVec::new();
        let mut next_free = 0usize;
        let max_i = seq.len() - BLOCK_LEN;
        for i in 0..=max_i {
            if i < next_free {
                continue;
            }
            if let Some(canon) = encode_canonical_16mer(&seq[i..i + BLOCK_LEN]) {
                if let Some(&kid) = kmer_to_id.get(&canon) {
                    let slot = &global_slots[kid as usize];
                    if slot.count <= MAX_BLOCK_GENOME_OCC {
                        selected_ids.push(kid);
                        next_free = i + BLOCK_LEN;
                    }
                }
            }
        }
        if selected_ids.len() < g_req {
            return None;
        }
        // Choose the `g_req` disjoint blocks (or all `selected_ids` if small) — notice `g_req`
        // disjoint blocks already satisfy the pigeonhole bound, and choosing the `g_req` blocks
        // with the smallest `count` among `selected_ids` minimizes decoy window count while
        // preserving exact pairwise disjointness!
        let mut ranked_ids: Vec<u32> = selected_ids.into_vec();
        ranked_ids.sort_by_key(|&kid| global_slots[kid as usize].count);
        ranked_ids.truncate(g_req);
        let mut hits_out = Vec::new();
        for (blk_ord, kid) in ranked_ids.into_iter().enumerate() {
            for &(c_idx, p0) in &global_slots[kid as usize].hits {
                hits_out.push((blk_ord, c_idx, p0));
            }
        }
        Some((hits_out.len(), hits_out))
    };

    // Step 4: Finalize per-request certificates & extract merged off-window decoy slices:
    let mut results = Vec::with_capacity(requests.len());
    for ((cl, _fr, _ctor), chk_res) in requests.iter().zip(req_checks) {
        let checks = match chk_res {
            Ok(v) => v,
            Err("split_guard") => {
                stats.rejected_split_guard += 1;
                results.push((false, Vec::new()));
                continue;
            }
            Err("unplaceable") => {
                stats.rejected_unconstructable_or_unplaceable += 1;
                results.push((false, Vec::new()));
                continue;
            }
            Err(_) => {
                stats.rejected_dual_repeat_or_window_cap += 1;
                results.push((false, Vec::new()));
                continue;
            }
        };

        let win_lo0 = cl.window_start0;
        let win_hi0 = cl.window_start0 + cl.full_reference.len();

        let mut all_queries_ok = true;
        let mut split_anchor_detected = false;
        let mut raw_intervals_by_contig: BTreeMap<u32, Vec<(usize, usize)>> = BTreeMap::new();

        for chk in &checks {
            let cand_f = chk
                .g_req_fwd
                .and_then(|g| certify_mate(&chk.q_fwd, g).map(|(nh, h)| (nh, h, chk.q_fwd.len())));
            let cand_r = chk.g_req_rev.and_then(|g| {
                certify_mate(&chk.rv_rev, g).map(|(nh, h)| (nh, h, chk.rv_rev.len()))
            });
            let chosen: Option<(Vec<Vec<(usize, u32, u32)>>, usize)> = match (cand_f, cand_r) {
                (Some(f), Some(r)) => {
                    if f.0 <= r.0 {
                        Some((vec![f.1], f.2))
                    } else {
                        Some((vec![r.1], r.2))
                    }
                }
                (Some(f), None) => Some((vec![f.1], f.2)),
                (None, Some(r)) => Some((vec![r.1], r.2)),
                (None, None) => chk.g_req_dual.and_then(|(gf, gr)| {
                    let (_, hf) = certify_mate(&chk.q_fwd, gf)?;
                    let (_, hr) = certify_mate(&chk.rv_rev, gr)?;
                    Some((vec![hf, hr], chk.q_fwd.len().max(chk.rv_rev.len())))
                }),
            };
            let Some((mate_hit_sets, anchor_len)) = chosen else {
                all_queries_ok = false;
                break;
            };

            // `[MEDIUM-2]` Theorem 2.4' `< 50 kb` cis-retrocopy split-anchor guard:
            // Detect multi-exon parent genes vs. intronless retrocopies by checking all `(blk_ord, p0)`
            // hits of each certified mate on each contig (prior to `f_guard` filtering). Two distinct
            // blocks `b_u != b_v` separated by `(250, 50_000] bp` form a novel spliced-exon pair iff
            // NEITHER `p_u` already has a colocalized `b_v` hit within `<= 250 bp` NOR `p_v` already
            // has a colocalized `b_u` hit within `<= 250 bp` (`!pu_has_bv && !pv_has_bu`).
            for m_hits in &mate_hit_sets {
                let mut mate_hits_by_contig: BTreeMap<u32, Vec<(usize, usize)>> = BTreeMap::new();
                for &(blk_ord, c_idx, p0_u32) in m_hits {
                    mate_hits_by_contig
                        .entry(c_idx)
                        .or_default()
                        .push((blk_ord, p0_u32 as usize));
                }
                for bpts in mate_hits_by_contig.values() {
                    if bpts.len() < 2 {
                        continue;
                    }
                    for i in 0..bpts.len() {
                        let (bu, pu) = bpts[i];
                        for j in (i + 1)..bpts.len() {
                            let (bv, pv) = bpts[j];
                            if bu == bv {
                                continue;
                            }
                            let dist = pu.abs_diff(pv);
                            if dist > 250 && dist <= MAX_CIS_RETROCOPY_SPAN_BP {
                                let pu_has_bv =
                                    bpts.iter().any(|&(b, p)| b == bv && p.abs_diff(pu) <= 250);
                                let pv_has_bu =
                                    bpts.iter().any(|&(b, p)| b == bu && p.abs_diff(pv) <= 250);
                                if !pu_has_bv && !pv_has_bu {
                                    split_anchor_detected = true;
                                    break;
                                }
                            }
                        }
                        if split_anchor_detected {
                            break;
                        }
                    }
                    if split_anchor_detected {
                        break;
                    }
                }
                if split_anchor_detected {
                    break;
                }
            }
            if split_anchor_detected {
                break;
            }
            let hits: Vec<(usize, u32, u32)> = mate_hit_sets.into_iter().flatten().collect();

            let pad = MAX_PAIR_SPAN_PAD_BP + anchor_len;
            // `[CRITICAL-1]` Fix: Clamp target-chrom decoy windows strictly around the tight focal
            // target guard `[f_guard_lo, f_guard_hi)` (`±25 bp` around focal indel envelope) rather
            // than the wide `[win_lo0, win_hi0)` cluster window! This eliminates ALL 3 failure modes:
            //   1) `p0` straddling `win_lo0`/`win_hi0` is never dropped,
            //   2) boundary-straddling segmental duplications spanning `[win_lo0 - X, win_lo0 + Y)` or
            //      `[win_hi0 - X, win_hi0 + Y)` stay 100% intact inside `[0, f_guard_lo)` / `[f_guard_hi, c_len)`, and
            //   3) even when `!cfg.enable_9c2_focal_distal_partition`, distal & inverted `-`-strand
            //      paralogs inside `[win_lo0, f_guard_lo)` or `[f_guard_hi, win_hi0)` are emitted and
            //      scored bidirectionally while `25 bp` focal exclusion prevents `1-bp` self-veto!
            let mut f_min_lo = usize::MAX;
            let mut f_max_hi = 0usize;
            for &(fi, _) in &cl.focal_targets {
                let s = &cl.sites[fi];
                f_min_lo = f_min_lo.min(s.pos0);
                f_max_hi = f_max_hi.max(s.pos0 + s.alleles[0].len());
            }
            let f_guard_lo = if f_min_lo == usize::MAX {
                win_lo0
            } else {
                f_min_lo.saturating_sub(25)
            };
            let f_guard_hi_raw = if f_max_hi == 0 {
                win_hi0
            } else {
                f_max_hi + 25
            };
            for (_blk_ord, c_idx, p0_u32) in hits {
                let p0 = p0_u32 as usize;
                let (ref c_name, c_len) = contigs[c_idx as usize];
                if c_name == &cl.chrom {
                    let f_guard_hi = f_guard_hi_raw.min(c_len);
                    if p0 >= f_guard_lo && p0 + BLOCK_LEN <= f_guard_hi {
                        // Direct hit inside the focal target indel core itself
                        continue;
                    }
                    if p0 < f_guard_lo {
                        let lo = p0.saturating_sub(pad);
                        let hi = (p0 + BLOCK_LEN + pad).min(f_guard_lo).min(c_len);
                        if hi > lo {
                            raw_intervals_by_contig
                                .entry(c_idx)
                                .or_default()
                                .push((lo, hi));
                        }
                    }
                    if p0 + BLOCK_LEN > f_guard_hi {
                        let lo = p0.saturating_sub(pad).max(f_guard_hi);
                        let hi = (p0 + BLOCK_LEN + pad).min(c_len);
                        if hi > lo {
                            raw_intervals_by_contig
                                .entry(c_idx)
                                .or_default()
                                .push((lo, hi));
                        }
                    }
                } else {
                    let lo = p0.saturating_sub(pad);
                    let hi = (p0 + BLOCK_LEN + pad).min(c_len);
                    if hi > lo {
                        raw_intervals_by_contig
                            .entry(c_idx)
                            .or_default()
                            .push((lo, hi));
                    }
                }
            }
        }

        if split_anchor_detected {
            stats.rejected_dual_repeat_or_window_cap += 1;
            results.push((false, Vec::new()));
            continue;
        }
        if !all_queries_ok {
            stats.rejected_dual_repeat_or_window_cap += 1;
            results.push((false, Vec::new()));
            continue;
        }

        let mut merged_slices: Vec<Vec<u8>> = Vec::new();
        let mut exceeded_cap = false;
        for (c_idx, mut ivs) in raw_intervals_by_contig {
            ivs.sort_unstable();
            let mut merged: Vec<(usize, usize)> = Vec::with_capacity(ivs.len());
            for (lo, hi) in ivs {
                if let Some(last) = merged.last_mut() {
                    if lo <= last.1 {
                        last.1 = last.1.max(hi);
                        continue;
                    }
                }
                merged.push((lo, hi));
            }
            let (ref c_name, _) = contigs[c_idx as usize];
            for (lo, hi) in merged {
                if merged_slices.len() >= MAX_EXTRA_DECOY_WINDOWS {
                    exceeded_cap = true;
                    break;
                }
                merged_slices.push(fa.fetch_upper(c_name, lo, hi)?);
            }
            if exceeded_cap {
                break;
            }
        }

        if exceeded_cap {
            stats.rejected_dual_repeat_or_window_cap += 1;
            results.push((false, Vec::new()));
            continue;
        }

        stats.certified_count += 1;
        stats.total_extra_decoy_windows += merged_slices.len();
        results.push((true, merged_slices));
    }

    Ok((results, stats))
}

#[pyfunction]
#[pyo3(signature = (fasta_path, reqs, insert_qual=20, num_threads=4, engine_config=None))]
pub fn certify_repeat_incomplete_batch_py(
    py: Python<'_>,
    fasta_path: &str,
    reqs: &Bound<'_, PyList>,
    insert_qual: u8,
    num_threads: usize,
    engine_config: Option<&Bound<'_, PyDict>>,
) -> PyResult<(Vec<(bool, Vec<String>)>, Py<PyDict>)> {
    let eng_cfg = Stage8EngineConfig::from_py_dict_opt(engine_config)?;
    let fa = get_or_open_safe_fasta(Path::new(fasta_path)).map_err(|e| {
        if e.kind() == io::ErrorKind::PermissionDenied {
            PyPermissionError::new_err(e.to_string())
        } else {
            PyIOError::new_err(e.to_string())
        }
    })?;

    let mut parsed_reqs: Vec<(CliClusterSpec, RepeatCertFragInput, CliIndelConstructor)> =
        Vec::with_capacity(reqs.len());
    for item in reqs.iter() {
        let tup = item.cast::<PyTuple>()?;
        if tup.len() != 3 {
            return Err(PyValueError::new_err(
                "certify_repeat_incomplete_batch_py expects 3-tuples (cluster_dict, ev_dict, constructor_str)",
            ));
        }
        let cl_d = tup.get_item(0)?.cast::<PyDict>()?.clone();
        let ev_d = tup.get_item(1)?.cast::<PyDict>()?.clone();
        let ctor_s: String = tup.get_item(2)?.extract()?;
        let ctor = CliIndelConstructor::parse(&ctor_s).map_err(PyValueError::new_err)?;
        let cl = parse_single_cluster_dict(&cl_d)?;

        let qname: String = ev_d
            .get_item("qname")?
            .ok_or_else(|| PyValueError::new_err("missing qname"))?
            .extract()?;
        let r1_s: String = ev_d
            .get_item("r1_seq")?
            .ok_or_else(|| PyValueError::new_err("missing r1_seq"))?
            .extract()?;
        let r1_q: Vec<u8> = ev_d
            .get_item("r1_qual")?
            .ok_or_else(|| PyValueError::new_err("missing r1_qual"))?
            .extract()?;
        let r2_s: String = ev_d
            .get_item("r2_seq")?
            .ok_or_else(|| PyValueError::new_err("missing r2_seq"))?
            .extract()?;
        let r2_q: Vec<u8> = ev_d
            .get_item("r2_qual")?
            .ok_or_else(|| PyValueError::new_err("missing r2_qual"))?
            .extract()?;
        let cycle_len: usize = match ev_d.get_item("cycle_len")? {
            Some(v) => v.extract()?,
            None => r1_s.len().max(r2_s.len()),
        };
        let has_split: bool = match ev_d.get_item("has_split_or_discordant_evidence")? {
            Some(v) => v.extract()?,
            None => false,
        };
        parsed_reqs.push((
            cl,
            RepeatCertFragInput {
                qname,
                r1_seq: r1_s.into_bytes().to_ascii_uppercase(),
                r1_qual: r1_q,
                r2_seq: r2_s.into_bytes().to_ascii_uppercase(),
                r2_qual: r2_q,
                cycle_len,
                has_split_or_discordant_evidence: has_split,
            },
            ctor,
        ));
    }

    let (raw_res, stats) = py
        .detach(|| {
            certify_repeat_incomplete_batch_with_config(
                &fa,
                &parsed_reqs,
                insert_qual,
                num_threads,
                &eng_cfg,
            )
        })
        .map_err(|e| PyIOError::new_err(e.to_string()))?;

    let mut py_res = Vec::with_capacity(raw_res.len());
    for (ok, vecs) in raw_res {
        let mut strs = Vec::with_capacity(vecs.len());
        for v in vecs {
            strs.push(
                String::from_utf8(v)
                    .map_err(|e| PyValueError::new_err(format!("Non-ASCII decoy slice: {e}")))?,
            );
        }
        py_res.push((ok, strs));
    }

    let stats_d = PyDict::new(py);
    stats_d.set_item("total_requests", stats.total_requests)?;
    stats_d.set_item("unique_queries_evaluated", stats.unique_queries_evaluated)?;
    stats_d.set_item("unique_canonical_16mers", stats.unique_canonical_16mers)?;
    stats_d.set_item("certified_count", stats.certified_count)?;
    stats_d.set_item("rejected_split_guard", stats.rejected_split_guard)?;
    stats_d.set_item(
        "rejected_unconstructable_or_unplaceable",
        stats.rejected_unconstructable_or_unplaceable,
    )?;
    stats_d.set_item(
        "rejected_dual_repeat_or_window_cap",
        stats.rejected_dual_repeat_or_window_cap,
    )?;
    stats_d.set_item("total_extra_decoy_windows", stats.total_extra_decoy_windows)?;
    stats_d.set_item(
        "fasta_scan_wall_s",
        (stats.fasta_scan_wall_s * 1000.0).round() / 1000.0,
    )?;

    Ok((py_res, stats_d.unbind()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::active_dag::MultiVariantSite;
    use tempfile::TempDir;

    #[test]
    fn packed_ref_sidecar_is_bit_identical_to_direct_fasta_scan() {
        let td = TempDir::new().unwrap();
        let fa_path = td.path().join("test_sidecar.fa");
        let fai_path = td.path().join("test_sidecar.fa.fai");
        let cache_dir = td.path().join("v7a_cache");

        // Build deterministic multi-contig FASTA with lowercase bases, 1..=5 `'N'`/IUPAC flanks, and >=6 `'N'` gaps:
        let mut x: u64 = 0x1234_5678_9ABC_DEF0;
        let mut rand_b = || -> u8 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGTacgt"[(x as usize) & 7]
        };
        let mut chr1 = Vec::with_capacity(4000);
        for _ in 0..4000 {
            chr1.push(rand_b());
        }
        let mut par = chr1[1850..2150].to_vec();
        par[25] = b'N';
        par[60] = b'R';
        par[95] = b'y';
        let mut chr2 = Vec::with_capacity(3000);
        for _ in 0..600 {
            chr2.push(rand_b());
        }
        chr2.extend_from_slice(b"NNNNNNNNNN");
        chr2.extend_from_slice(&par);
        chr2.extend_from_slice(b"NNN");
        for _ in 0..1800 {
            chr2.push(rand_b());
        }

        {
            let mut wf = File::create(&fa_path).unwrap();
            let mut fai_s = String::new();
            let mut off = 0_u64;
            for (nm, seq) in [("chr1", &chr1), ("chr2", &chr2)] {
                let hdr = format!(">{nm}\n");
                wf.write_all(hdr.as_bytes()).unwrap();
                off += hdr.len() as u64;
                wf.write_all(seq).unwrap();
                wf.write_all(b"\n").unwrap();
                fai_s.push_str(&format!(
                    "{nm}\t{}\t{off}\t{}\t{}\n",
                    seq.len(),
                    seq.len(),
                    seq.len() + 1
                ));
                off += (seq.len() + 1) as u64;
            }
            fs::write(&fai_path, fai_s).unwrap();
        }

        let fa = SafeIndexedFasta::open(&fa_path).unwrap();
        let chr1_up = chr1.to_ascii_uppercase();
        let cl = CliClusterSpec {
            cluster_id: "c1".into(),
            chrom: "chr1".into(),
            window_start0: 1400,
            full_reference: chr1_up[1400..2600].to_vec(),
            sites: vec![MultiVariantSite {
                pos0: 2000,
                alleles: vec![
                    vec![chr1_up[2000]],
                    vec![chr1_up[2000], b'G', b'T', b'A', b'C', b'G', b'T'],
                ],
                donor_gt: [0, 1],
                phase_set: Some(1),
                is_held_out_truth_marker: false,
            }],
            focal_targets: vec![(0, "chr1:2001:ins".into())],
        };
        let r1 = chr1_up[1955..2045].to_vec();
        let r2 = revcomp(&chr1_up[2060..2150]);
        let reqs = vec![(
            cl,
            RepeatCertFragInput {
                qname: "q1".into(),
                r1_seq: r1,
                r1_qual: vec![35; 90],
                r2_seq: r2,
                r2_qual: vec![35; 90],
                cycle_len: 90,
                has_split_or_discordant_evidence: false,
            },
            CliIndelConstructor::Twin5p,
        )];

        // 1) Direct `SafeIndexedFasta` byte scan:
        let pool = shared_rayon_pool(2).unwrap();
        let mut contigs: Vec<(String, usize)> = fa
            .contig_lengths()
            .iter()
            .map(|(k, &v)| (k.clone(), v as usize))
            .collect();
        contigs.sort_by(|a, b| a.0.cmp(&b.0));
        let ident = compute_ref_identity(&fa, &contigs).unwrap();

        let cfg_def = Stage8EngineConfig::default();
        let (res_direct, st_direct) =
            certify_repeat_incomplete_batch_inner(&fa, &reqs, 20, 2, &cfg_def, Some(None)).unwrap();

        // 2) Cold `PackedRefIndex` build + disk write + disk reload:
        let built = build_packed_ref_index(&fa, &contigs, ident, pool).unwrap();
        let sc_path = cache_dir.join("sidecar.bin");
        write_packed_sidecar_atomic(&built, &sc_path).unwrap();
        let reloaded = read_packed_sidecar(&sc_path, ident, &contigs).unwrap();
        assert_eq!(built.acgt_runs.len(), reloaded.acgt_runs.len());
        assert_eq!(built.ambig_windows, reloaded.ambig_windows);

        let (res_packed_cold, st_packed_cold) = certify_repeat_incomplete_batch_inner(
            &fa,
            &reqs,
            20,
            2,
            &cfg_def,
            Some(Some(&cache_dir)),
        )
        .unwrap();
        let (res_packed_warm, st_packed_warm) = certify_repeat_incomplete_batch_inner(
            &fa,
            &reqs,
            20,
            2,
            &cfg_def,
            Some(Some(&cache_dir)),
        )
        .unwrap();

        assert_eq!(res_direct, res_packed_cold);
        assert_eq!(res_direct, res_packed_warm);
        assert_eq!(st_direct.certified_count, st_packed_cold.certified_count);
        assert_eq!(st_direct.certified_count, st_packed_warm.certified_count);
        assert_eq!(
            st_direct.total_extra_decoy_windows,
            st_packed_warm.total_extra_decoy_windows
        );
        assert!(res_packed_warm[0].0 && !res_packed_warm[0].1.is_empty());
    }
}
