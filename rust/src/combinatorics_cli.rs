#![forbid(unsafe_code)]
//! Stage 4.3 Production Rust Engine for First-Class WASP2 Indel & Joint CLI (`combinatorics_cli.rs`).
//!
//! Exposes PyO3 batch entrypoints backing `wasp2-map make-reads`, `wasp2-map filter-remapped`,
//! and `wasp2-count count-variants` under `--variants {indel, joint}`:
//! - Constructors: `twin5p` (`2A_twin5p`, default) and `shared-footprint` (`2B_shared_footprint`),
//! - Admission: simultaneous `1B_expanded_admission` + nested `1A_common_support` (`1A <= 1B`),
//! - Multi-variant / Phase Background: `marginalized` (`3A`, default), `robust-agreement` (`3C`),
//!   and `maximized` (`3B`) over `active_dag` deduplicated 4-path focal counterfactuals.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::sync::OnceLock;

use flate2::read::MultiGzDecoder;
use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};

use crate::active_dag::{
    build_active_dag_compressed_pairs, CompressedBackgroundPair, MultiVariantSite,
};
use crate::combinatorics_types::EquivalenceEnvelope;
use crate::fast_kernels::{
    align_mate_to_span_ops, free_end_viterbi_fr_pair_score_pruned,
    free_end_viterbi_fr_pair_score_pruned_cached, free_end_viterbi_spans_localized_cached,
    free_end_viterbi_spans_localized_fast, iupac_union_byte, myers_semiglobal_min_edits,
    viterbi_mate_upper_bound, FragmentMateSliceCache, PrecomputedMateBound,
};
use crate::stage8_ablations::{
    best_fr_placement_stage8, compute_haplotype_inferred_log_odds_8e1, detect_focal_repeat_tract,
    score_decoy_bidir_stage8, score_decoy_unidir_stage8, score_target_haplotype_stage8,
    should_abstain_high_slip_stutter, Stage8EngineConfig, Stage8TargetEval,
};

pub fn shared_rayon_pool(num_threads: usize) -> Result<&'static rayon::ThreadPool, String> {
    static POOLS: [OnceLock<rayon::ThreadPool>; 17] = [
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
        OnceLock::new(),
    ];
    let n = num_threads.clamp(1, 16);
    if let Some(p) = POOLS[n].get() {
        return Ok(p);
    }
    let built = rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .build()
        .map_err(|e| format!("rayon pool error: {e}"))?;
    let _ = POOLS[n].set(built);
    Ok(POOLS[n].get().expect("pool initialized"))
}

const LN_100: f64 = 4.605_170_185_988_092;
const LN_1000: f64 = 6.907_755_278_982_137;
const MAX_CREDIBLE_BG_CHECK: usize = 4;
const MAX_READ_INDEL_TRANSPORT_BP: usize = 5;
const DEFAULT_ANCHOR_FLANK: usize = 8;
const ACTIVE_SUBWINDOW_PAD_BP: usize = 56;
const MIN_PROPER_SPAN_BP: usize = 25;
const MAX_PROPER_SPAN_BP: usize = 1050;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CliIndelConstructor {
    Twin5p,
    SharedFootprint,
}

impl CliIndelConstructor {
    pub fn parse(raw: &str) -> Result<Self, String> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "twin5p" | "2a_twin5p" | "2a" => Ok(Self::Twin5p),
            "shared-footprint" | "shared_footprint" | "2b_shared_footprint" | "2b" => {
                Ok(Self::SharedFootprint)
            }
            other => Err(format!(
                "unsupported --indel-constructor '{other}'; expected 'twin5p' or 'shared-footprint'"
            )),
        }
    }

    pub fn code(&self) -> &'static str {
        match self {
            Self::Twin5p => "twin5p",
            Self::SharedFootprint => "shared-footprint",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CliBackgroundPolicy {
    Marginalized,
    RobustAgreement,
    Maximized,
}

impl CliBackgroundPolicy {
    pub fn parse(raw: &str) -> Result<Self, String> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "marginalized" | "3a_marginalized" | "3a" => Ok(Self::Marginalized),
            "robust-agreement" | "robust_agreement" | "3c_robust_agreement" | "3c" => {
                Ok(Self::RobustAgreement)
            }
            "maximized" | "3b_maximized" | "3b" => Ok(Self::Maximized),
            other => Err(format!(
                "unsupported --indel-background-policy '{other}'; expected 'marginalized', 'robust-agreement', or 'maximized'"
            )),
        }
    }

    pub fn code(&self) -> &'static str {
        match self {
            Self::Marginalized => "marginalized",
            Self::RobustAgreement => "robust-agreement",
            Self::Maximized => "maximized",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CliClusterSpec {
    pub cluster_id: String,
    pub chrom: String,
    pub window_start0: usize,
    pub full_reference: Vec<u8>,
    pub sites: Vec<MultiVariantSite>,
    /// Indices into `sites` that are eligible focal target indels (`(site_idx, locus_id)`).
    pub focal_targets: Vec<(usize, String)>,
}

#[derive(Clone, Debug)]
pub struct CliFragmentPrepInput {
    pub qname: String,
    pub cluster_index: usize,
    pub r1_seq: Vec<u8>,
    pub r1_qual: Vec<u8>,
    pub r2_seq: Vec<u8>,
    pub r2_qual: Vec<u8>,
    pub cycle_len: usize,
}

#[derive(Clone, Debug)]
pub struct CliFragmentEvalInput {
    pub qname: String,
    pub cluster_index: usize,
    pub r1_seq: Vec<u8>,
    pub r1_qual: Vec<u8>,
    pub r2_seq: Vec<u8>,
    pub r2_qual: Vec<u8>,
    pub cycle_len: usize,
    pub decoy_windows: Vec<Vec<u8>>,
    pub decoy_windows_are_unidirectional: bool,
    pub mapper_search_incomplete: bool,
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct EmittedFastqPair {
    pub r1_seq: Vec<u8>,
    pub r1_qual: Vec<u8>,
    pub r2_seq: Vec<u8>,
    pub r2_qual: Vec<u8>,
}

#[derive(Clone, Debug)]
pub struct FocalTargetVerdict {
    pub locus_id: String,
    pub accepted_1b: bool,
    pub accepted_1a: bool,
    /// `"REF"`, `"ALT"`, or `"UNRESOLVED"`.
    pub call: &'static str,
    pub reason: &'static str,
    pub log_odds_alt_vs_ref: f64,
    pub min_competitor_margin_nats: f64,
    pub best_ref_score: f64,
    pub best_alt_score: f64,
    pub best_obs_decoy_score: f64,
    pub best_cf_decoy_score: f64,
    pub distinct_queries: usize,
    pub active_dag_paths: usize,
    pub haplotype_inferred_accepted: bool,
    pub haplotype_inferred_call: &'static str,
    pub haplotype_inferred_log_odds: f64,
}

pub(crate) fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'N',
        })
        .collect()
}

pub(crate) fn logsumexp_weighted(terms: &[(f64, usize)]) -> f64 {
    let max_v = terms
        .iter()
        .map(|&(v, _)| v)
        .fold(f64::NEG_INFINITY, f64::max);
    if !max_v.is_finite() {
        return f64::NEG_INFINITY;
    }
    let total_w: usize = terms.iter().map(|&(_, w)| w).sum();
    if total_w == 0 {
        return f64::NEG_INFINITY;
    }
    let sum_exp: f64 = terms
        .iter()
        .map(|&(v, w)| {
            if v.is_finite() {
                (w as f64) * (v - max_v).exp()
            } else {
                0.0
            }
        })
        .sum();
    max_v + (sum_exp / (total_w as f64)).ln()
}

fn sanitize_acgt(seq: &mut [u8]) {
    for b in seq {
        *b = match b.to_ascii_uppercase() {
            b'A' => b'A',
            b'C' => b'C',
            b'G' => b'G',
            b'T' => b'T',
            _ => b'A',
        };
    }
}

/// Stage `9C.2`: Focal-locus restricted inward FR scorer (`P_focal`) on `hap`,
/// ensuring distal repeats far outside `[e0 - 32, e1_hap + 32]` cannot masquerade
/// as focal allele support while preserving full `32 bp` indel/gap slack around `[e0, e1_hap)`.
fn score_focal_window_9c2_cached(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    hap: &[u8],
    e0: usize,
    e1_hap: usize,
    cache: &mut FragmentMateSliceCache,
) -> f64 {
    let m = hap.len();
    if m == 0 {
        return f64::NEG_INFINITY;
    }
    let focal_lo = e0.saturating_sub(32);
    let focal_hi = (e1_hap + 32).min(m);
    let neg = f64::NEG_INFINITY;
    let (_, f_spans) =
        free_end_viterbi_spans_localized_cached(q_fwd, qual_fwd, false, hap, 0, m, cache);
    if f_spans.is_empty() {
        return neg;
    }
    let (_, r_spans) =
        free_end_viterbi_spans_localized_cached(q_rev, qual_rev, true, hap, 0, m, cache);
    if r_spans.is_empty() {
        return neg;
    }
    let overlaps_focal = |f0: usize, r1: usize| -> bool {
        if focal_lo >= focal_hi {
            f0 <= focal_lo && r1 >= focal_lo
        } else {
            f0 < focal_hi && r1 > focal_lo
        }
    };
    let mut best_pair = neg;
    let mut crossed_candidates: Vec<(f64, usize, usize)> = Vec::new();
    for &(sf, f0_min, _, f1) in &f_spans {
        for &(sr, _, r0_max, r1) in &r_spans {
            if f1 <= r1 && overlaps_focal(f0_min, r1) {
                if f0_min <= r0_max {
                    if sf + sr > best_pair {
                        best_pair = sf + sr;
                    }
                } else if sf + sr > best_pair {
                    crossed_candidates.push((sf + sr, r0_max, f0_min));
                }
            }
        }
    }
    if !crossed_candidates.is_empty() {
        crossed_candidates.sort_by(|a, b| b.0.total_cmp(&a.0));
        let mut tried_splits: Vec<usize> = Vec::new();
        for (upper_sc, r0_max, f0_min) in crossed_candidates {
            if upper_sc <= best_pair || tried_splits.len() >= 6 {
                break;
            }
            let mid = r0_max + (f0_min - r0_max) / 2;
            for split in [r0_max, mid, f0_min] {
                if tried_splits.len() >= 6 || tried_splits.contains(&split) {
                    continue;
                }
                tried_splits.push(split);
                let f_sub = if split == f0_min {
                    f_spans.clone()
                } else {
                    free_end_viterbi_spans_localized_cached(
                        q_fwd, qual_fwd, false, hap, 0, split, cache,
                    )
                    .1
                };
                if f_sub.is_empty() {
                    continue;
                }
                let r_sub = if split == r0_max {
                    r_spans.clone()
                } else {
                    free_end_viterbi_spans_localized_cached(
                        q_rev, qual_rev, true, hap, split, m, cache,
                    )
                    .1
                };
                for &(sf, f0_s, _, f1) in &f_sub {
                    for &(sr, _, r0_s, r1) in &r_sub {
                        if f0_s <= r0_s
                            && f1 <= r1
                            && overlaps_focal(f0_s, r1)
                            && sf + sr > best_pair
                        {
                            best_pair = sf + sr;
                        }
                    }
                }
            }
        }
    }
    best_pair
}

/// Stage `9C.2`: Scores ectopic in-window paralog placements (`P_distal`) on `+` and `-` (`revcomp`)
/// strands of `cand_hap` relative to the intended focal placement `[t_f0, t_r1)` on `target_hap`.
/// Zero-length deletions (`e1_target == e0`) and focal palindromes (`[M - rc_r1, M - rc_f0) ≈ [t_f0, t_r1)`)
/// have `0` outer-endpoint displacement and therefore never self-veto.
#[allow(clippy::too_many_arguments)]
fn max_ectopic_in_window_score_9c2_cached(
    fwd_b: &PrecomputedMateBound<'_>,
    rev_b: &PrecomputedMateBound<'_>,
    cand_hap: &[u8],
    e0: usize,
    e1_cand: usize,
    t_f0: usize,
    t_r1: usize,
    e1_target: usize,
    delta_abs: usize,
    cutoff_nats: f64,
    cache: &mut FragmentMateSliceCache,
) -> f64 {
    let m = cand_hap.len();
    if m < MIN_PROPER_SPAN_BP {
        return f64::NEG_INFINITY;
    }
    let disp_thresh = delta_abs + 16;
    let is_ectopic = |p0: usize, p1: usize| -> bool {
        let map_pos = |pos: usize| -> usize {
            if pos <= e0 {
                pos
            } else if pos >= e1_cand {
                e1_target + (pos - e1_cand)
            } else {
                e0 + (pos - e0).min(e1_target.saturating_sub(e0))
            }
        };
        let p0_h = map_pos(p0);
        let p1_h = map_pos(p1);
        p0_h.abs_diff(t_f0) > disp_thresh || p1_h.abs_diff(t_r1) > disp_thresh
    };

    let mut best_ect = f64::NEG_INFINITY;

    // 1. `+` strand of `cand_hap` (reuses `FragmentMateSliceCache` across focal & outer slices!):
    let pass_fwd = if cutoff_nats.is_finite() {
        let ed_f = fwd_b.min_edits(cand_hap);
        let ub_f = fwd_b.upper_bound_for_edits(ed_f);
        if ub_f < fwd_b.fit_floor - 1e-9 {
            false
        } else {
            let ed_r = rev_b.min_edits(cand_hap);
            let ub_r = rev_b.upper_bound_for_edits(ed_r);
            ub_r >= rev_b.fit_floor - 1e-9 && ub_f + ub_r >= cutoff_nats - 1e-9
        }
    } else {
        true
    };
    if pass_fwd {
        let (_, f_spans) = free_end_viterbi_spans_localized_cached(
            fwd_b.query,
            fwd_b.qual,
            false,
            cand_hap,
            0,
            m,
            cache,
        );
        if !f_spans.is_empty() {
            let (_, r_spans) = free_end_viterbi_spans_localized_cached(
                rev_b.query,
                rev_b.qual,
                true,
                cand_hap,
                0,
                m,
                cache,
            );
            for &(sf, f0_min, f0_max, f1) in &f_spans {
                for &(sr, _, r0_max, r1) in &r_spans {
                    if f0_min <= r0_max && f1 <= r1 && sf + sr > best_ect {
                        for cand_f0 in [f0_min, f0_max.min(r0_max)] {
                            let sp = r1.saturating_sub(cand_f0);
                            if (MIN_PROPER_SPAN_BP..=MAX_PROPER_SPAN_BP).contains(&sp)
                                && is_ectopic(cand_f0, r1)
                            {
                                best_ect = best_ect.max(sf + sr);
                            }
                        }
                    }
                }
            }
        }
    }

    // 2. `-` strand (`revcomp(cand_hap)`):
    let rc_cand = revcomp(cand_hap);
    let eff_cut = cutoff_nats.max(best_ect);
    let pass_rev = if eff_cut.is_finite() {
        let lb_f = fwd_b.pigeonhole_min_edits_lb(&rc_cand);
        if fwd_b.upper_bound_for_edits(lb_f) < fwd_b.fit_floor - 1e-9 {
            false
        } else {
            let ed_f = fwd_b.min_edits(&rc_cand);
            let ub_f = fwd_b.upper_bound_for_edits(ed_f);
            if ub_f < fwd_b.fit_floor - 1e-9 {
                false
            } else {
                let lb_r = rev_b.pigeonhole_min_edits_lb(&rc_cand);
                let ub_r_lb = rev_b.upper_bound_for_edits(lb_r);
                if ub_r_lb < rev_b.fit_floor - 1e-9 || ub_f + ub_r_lb < eff_cut - 1e-9 {
                    false
                } else {
                    let ed_r = rev_b.min_edits(&rc_cand);
                    let ub_r = rev_b.upper_bound_for_edits(ed_r);
                    ub_r >= rev_b.fit_floor - 1e-9 && ub_f + ub_r >= eff_cut - 1e-9
                }
            }
        }
    } else {
        true
    };
    if pass_rev {
        let (_, f_spans) = free_end_viterbi_spans_localized_cached(
            fwd_b.query,
            fwd_b.qual,
            false,
            &rc_cand,
            0,
            m,
            cache,
        );
        if !f_spans.is_empty() {
            let (_, r_spans) = free_end_viterbi_spans_localized_cached(
                rev_b.query,
                rev_b.qual,
                true,
                &rc_cand,
                0,
                m,
                cache,
            );
            for &(sf, rc_f0_min, rc_f0_max, rc_f1) in &f_spans {
                for &(sr, _, rc_r0_max, rc_r1) in &r_spans {
                    if rc_f0_min <= rc_r0_max && rc_f1 <= rc_r1 && rc_r1 <= m && sf + sr > best_ect
                    {
                        for rc_f0 in [rc_f0_min, rc_f0_max.min(rc_r0_max)] {
                            let sp = rc_r1.saturating_sub(rc_f0);
                            let p0 = m - rc_r1;
                            let p1 = m - rc_f0;
                            if (MIN_PROPER_SPAN_BP..=MAX_PROPER_SPAN_BP).contains(&sp)
                                && is_ectopic(p0, p1)
                            {
                                best_ect = best_ect.max(sf + sr);
                            }
                        }
                    }
                }
            }
        }
    }

    best_ect
}

/// Stage `9C.2`: Builds IUPAC-masked outer left `[window_start0..sub_start0)` and outer right
/// `[sub_end0..window_end0)` slices of `cluster.full_reference` so in-window ectopic paralog
/// checks cover 100% of `[win_lo0, win_hi0)` (never cropped by `active_bounds_for_focal`).
fn build_outer_flank_iupac_9c2(
    cluster: &CliClusterSpec,
    sub_start0: usize,
    sub_end0: usize,
) -> (Vec<u8>, Vec<u8>) {
    let w0 = cluster.window_start0;
    let w1 = w0 + cluster.full_reference.len();
    let mask_slice = |lo0: usize, hi0: usize| -> Vec<u8> {
        if hi0 <= lo0 || lo0 < w0 || hi0 > w1 {
            return Vec::new();
        }
        let mut out = cluster.full_reference[lo0 - w0..hi0 - w0].to_vec();
        for s in &cluster.sites {
            if s.pos0 >= lo0 && s.pos0 < hi0 && s.alleles.len() >= 2 {
                let d0 = s.donor_gt[0] as usize;
                let d1 = s.donor_gt[1] as usize;
                if d0 < s.alleles.len()
                    && d1 < s.alleles.len()
                    && s.alleles[d0].len() == 1
                    && s.alleles[d1].len() == 1
                {
                    out[s.pos0 - lo0] = crate::fast_kernels::iupac_marker_union_byte(
                        s.alleles[d0][0],
                        s.alleles[d1][0],
                    );
                }
            }
        }
        out
    };
    (mask_slice(w0, sub_start0), mask_slice(sub_end0, w1))
}

#[inline]
fn stitch_full_window_9c2(prefix: &[u8], inner: &[u8], suffix: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(prefix.len() + inner.len() + suffix.len());
    out.extend_from_slice(prefix);
    out.extend_from_slice(inner);
    out.extend_from_slice(suffix);
    out
}

/// Locates exact best inward FR placement `(score, f0, f1, r0, r1)` of `(q_fwd, q_rev_genomic)` on `hap`,
/// memoizing localized mate Viterbi spans via `FragmentMateSliceCache`.
fn best_fr_placement_cached(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    hap: &[u8],
    cache: &mut FragmentMateSliceCache,
) -> Option<(f64, usize, usize, usize, usize)> {
    let m = hap.len();
    let (_, f_spans) =
        free_end_viterbi_spans_localized_cached(q_fwd, qual_fwd, false, hap, 0, m, cache);
    let (_, r_spans) =
        free_end_viterbi_spans_localized_cached(q_rev, qual_rev, true, hap, 0, m, cache);
    let mut best: Option<(f64, usize, usize, usize, usize)> = None;
    for &(sf, f0_min, f0_max, f1) in &f_spans {
        if f0_min != f0_max {
            continue;
        }
        for &(sr, r0_min, r0_max, r1) in &r_spans {
            if r0_min != r0_max || f1 > r1 || f0_min > r0_max {
                continue;
            }
            let span = r1 - f0_min;
            if (MIN_PROPER_SPAN_BP..=MAX_PROPER_SPAN_BP).contains(&span)
                && best.is_none_or(|b| sf + sr > b.0)
            {
                best = Some((sf + sr, f0_min, f1, r0_min, r1));
            }
        }
    }
    best
}

/// Locates exact best inward FR placement `(score, f0, f1, r0, r1)` of `(q_fwd, q_rev_genomic)` on `hap`.
fn best_fr_placement(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    hap: &[u8],
) -> Option<(f64, usize, usize, usize, usize)> {
    let m = hap.len();
    let (_, f_spans) = free_end_viterbi_spans_localized_fast(q_fwd, qual_fwd, hap, 0, m);
    let (_, r_spans) = free_end_viterbi_spans_localized_fast(q_rev, qual_rev, hap, 0, m);
    let mut best: Option<(f64, usize, usize, usize, usize)> = None;
    for &(sf, f0_min, f0_max, f1) in &f_spans {
        if f0_min != f0_max {
            continue;
        }
        for &(sr, r0_min, r0_max, r1) in &r_spans {
            if r0_min != r0_max || f1 > r1 || f0_min > r0_max {
                continue;
            }
            let span = r1 - f0_min;
            if (MIN_PROPER_SPAN_BP..=MAX_PROPER_SPAN_BP).contains(&span)
                && best.is_none_or(|b| sf + sr > b.0)
            {
                best = Some((sf + sr, f0_min, f1, r0_min, r1));
            }
        }
    }
    best
}

/// General equivalence / divergent-core envelope supporting pure indels (`lcp + lcs >= min_len`),
/// 1 bp SNVs, MNVs, and complex delins (`lcp + lcs < min_len`) without panicking.
fn compute_general_envelope(h_ref: &[u8], h_alt: &[u8]) -> EquivalenceEnvelope {
    let min_len = h_ref.len().min(h_alt.len());
    let lcp = h_ref
        .iter()
        .zip(h_alt.iter())
        .take_while(|(a, b)| a == b)
        .count();
    let lcs = h_ref
        .iter()
        .rev()
        .zip(h_alt.iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    let (env_start, env_end_ref, env_end_alt) = if lcp + lcs >= min_len {
        let right_flank = min_len - lcp;
        (
            min_len - lcs,
            h_ref.len() - right_flank,
            h_alt.len() - right_flank,
        )
    } else {
        (lcp, h_ref.len() - lcs, h_alt.len() - lcs)
    };
    EquivalenceEnvelope {
        env_start,
        env_end_ref,
        env_end_alt,
        len_ref: env_end_ref - env_start,
        len_alt: env_end_alt - env_start,
        delta_abs: h_ref.len().abs_diff(h_alt.len()),
    }
}

/// Checks `1A_common_support` geometric eligibility on `(src_hap, opp_hap)` for placement `(f0, f1, r0, r1)`.
fn check_common_support_1a_on_pair(
    f0: usize,
    f1: usize,
    r0: usize,
    r1: usize,
    cycle_len: usize,
    src_hap: &[u8],
    opp_hap: &[u8],
    anchor_flank: usize,
) -> bool {
    if src_hap == opp_hap {
        return false;
    }
    let env: EquivalenceEnvelope = compute_general_envelope(src_hap, opp_hap);
    let e0 = env.env_start;
    let e1_src = env.env_end_ref;
    let e1_opp = env.env_end_alt;
    let len_src = e1_src - e0;
    let len_opp = e1_opp - e0;
    // Fixed-length 1 bp SNV focal target inside a joint cluster has zero length delta:
    if len_src == 1 && len_opp == 1 {
        return (f0 <= e0 && f1 > e0) || (r0 <= e0 && r1 > e0);
    }
    let d_sh = len_opp.saturating_sub(len_src);
    let frag_len = r1.saturating_sub(f0);
    let is_cycle_capped = frag_len > cycle_len;

    // Outer endpoints must reside strictly outside `[e0, e1_src]`:
    if (f0 >= e0 && f0 <= e1_src)
        || (f1 >= e0 && f1 <= e1_src)
        || (r0 >= e0 && r0 <= e1_src)
        || (r1 >= e0 && r1 <= e1_src)
    {
        return false;
    }

    // Inner mate boundary straddling exclusion (`Guard V41-C` parity):
    let strip_lo = e0.saturating_sub(d_sh);
    let strip_hi = e1_src + d_sh;
    if r0 > f0 && r0 >= strip_lo && r0 < strip_hi {
        return false;
    }
    if f1 < r1 && f1 > strip_lo && f1 <= strip_hi {
        return false;
    }

    let surplus_3p = if is_cycle_capped { d_sh } else { 0 };
    let reg_fwd_only =
        f0 + anchor_flank <= e0 && f1 >= e1_src + anchor_flank + surplus_3p && r0 >= e1_src + d_sh;
    let reg_rev_only =
        r1 >= e1_src + anchor_flank && r0 + anchor_flank + surplus_3p <= e0 && f1 + d_sh <= e0;
    let reg_dual = r0 + anchor_flank <= e0 && f1 >= e1_src + anchor_flank + surplus_3p;

    reg_fwd_only || reg_rev_only || reg_dual
}

/// Safe gapped mate transporter for `2A_twin5p` when `(m1 - m0) != obs_s.len()` (`1-5 bp` read indels).
fn transport_gapped_mate_2a(
    m0: usize,
    m1: usize,
    obs_s: &[u8],
    obs_q: &[u8],
    is_fwd_mate: bool,
    target_len: usize,
    opp_anchor_5p: usize,
    src_hap: &[u8],
    opp_hap: &[u8],
    e0: usize,
    e1_src: usize,
    e1_opp: usize,
    insert_qual: u8,
) -> Option<(Vec<u8>, Vec<u8>)> {
    if m0 >= m1 || m1 > src_hap.len() || target_len < 8 || obs_s.len() != obs_q.len() {
        return None;
    }
    let ops = align_mate_to_span_ops(obs_s, obs_q, &src_hap[m0..m1])?;
    let mut s_buf = Vec::with_capacity(target_len + 32);
    let mut q_buf = Vec::with_capacity(target_len + 32);

    let overlaps_env = m0 < e1_src && m1 > e0;
    let opp_env_lo = if m0 <= e0 {
        e0
    } else {
        (e0 + (m0 - e0).min(e1_opp - e0)).min(e1_opp)
    };
    let opp_env_hi = if m1 >= e1_src {
        e1_opp
    } else {
        e1_opp
            .saturating_sub((e1_src - m1).min(e1_opp - e0))
            .max(opp_env_lo)
    };

    let mut emitted_env = false;
    for (op, q_idx, r_rel) in ops {
        let src_pos = m0 + r_rel;
        if src_pos < e0 {
            if matches!(op, b'M' | b'I') {
                s_buf.push(*obs_s.get(q_idx)?);
                q_buf.push(*obs_q.get(q_idx)?);
            }
        } else if src_pos < e1_src {
            if overlaps_env && !emitted_env {
                emitted_env = true;
                if (e1_src - e0) == 1 && (e1_opp - e0) == 1 && opp_env_lo < opp_env_hi {
                    s_buf.push(*opp_hap.get(e0)?);
                    let qv = if matches!(op, b'M' | b'I') {
                        *obs_q.get(q_idx).unwrap_or(&insert_qual)
                    } else {
                        insert_qual
                    };
                    q_buf.push(qv);
                } else if opp_env_lo < opp_env_hi && opp_env_hi <= opp_hap.len() {
                    s_buf.extend_from_slice(&opp_hap[opp_env_lo..opp_env_hi]);
                    q_buf.extend(std::iter::repeat_n(insert_qual, opp_env_hi - opp_env_lo));
                }
            }
        } else {
            if overlaps_env && !emitted_env {
                emitted_env = true;
                if opp_env_lo < opp_env_hi && opp_env_hi <= opp_hap.len() {
                    s_buf.extend_from_slice(&opp_hap[opp_env_lo..opp_env_hi]);
                    q_buf.extend(std::iter::repeat_n(insert_qual, opp_env_hi - opp_env_lo));
                }
            }
            if matches!(op, b'M' | b'I') {
                s_buf.push(*obs_s.get(q_idx)?);
                q_buf.push(*obs_q.get(q_idx)?);
            }
        }
    }
    if overlaps_env && !emitted_env && opp_env_lo < opp_env_hi && opp_env_hi <= opp_hap.len() {
        s_buf.extend_from_slice(&opp_hap[opp_env_lo..opp_env_hi]);
        q_buf.extend(std::iter::repeat_n(insert_qual, opp_env_hi - opp_env_lo));
    }

    // Adjust strictly at the 3' end so the strand-matched 5' anchor is preserved:
    if is_fwd_mate {
        if s_buf.len() > target_len {
            s_buf.truncate(target_len);
            q_buf.truncate(target_len);
        } else if s_buf.len() < target_len {
            let need = target_len - s_buf.len();
            let ext_start = if m1 <= e0 {
                m1
            } else if m1 >= e1_src {
                e1_opp + (m1 - e1_src)
            } else {
                opp_env_hi
            }
            .max(opp_anchor_5p)
            .min(opp_hap.len());
            let ext_end = (ext_start + need).min(opp_hap.len());
            s_buf.extend_from_slice(&opp_hap[ext_start..ext_end]);
            q_buf.extend(std::iter::repeat_n(insert_qual, ext_end - ext_start));
        }
    } else if s_buf.len() > target_len {
        let drop_n = s_buf.len() - target_len;
        s_buf.drain(..drop_n);
        q_buf.drain(..drop_n);
    } else if s_buf.len() < target_len {
        let need = target_len - s_buf.len();
        let ext_end = if m0 <= e0 {
            m0
        } else if m0 >= e1_src {
            e1_opp + (m0 - e1_src)
        } else {
            opp_env_lo
        }
        .min(opp_anchor_5p)
        .min(opp_hap.len());
        let ext_start = ext_end.saturating_sub(need);
        let mut pre_s = opp_hap[ext_start..ext_end].to_vec();
        let mut pre_q = vec![insert_qual; ext_end - ext_start];
        pre_s.extend_from_slice(&s_buf);
        pre_q.extend_from_slice(&q_buf);
        s_buf = pre_s;
        q_buf = pre_q;
    }

    if s_buf.len() < 8 || s_buf.len() != q_buf.len() {
        return None;
    }
    sanitize_acgt(&mut s_buf);
    Some((s_buf, q_buf))
}

/// `2A_twin5p` (`FixedCycleStrandMatched5p`) counterfactual query constructor on `(src_hap -> opp_hap)`.
/// Hardened in Stage 8R.2b with independent dual-span `opp_r1` and safe `1-5 bp` read-indel transport.
#[allow(dead_code)]
pub(crate) fn construct_2a_twin5p(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    cycle_len: usize,
    insert_qual: u8,
    src_hap: &[u8],
    opp_hap: &[u8],
) -> Option<((Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>), bool)> {
    construct_2a_twin5p_with_cfg(
        q_fwd,
        qual_fwd,
        q_rev,
        qual_rev,
        cycle_len,
        insert_qual,
        src_hap,
        opp_hap,
        &Stage8EngineConfig::default(),
    )
}

pub(crate) fn construct_2a_twin5p_with_cfg(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    cycle_len: usize,
    insert_qual: u8,
    src_hap: &[u8],
    opp_hap: &[u8],
    cfg: &Stage8EngineConfig,
) -> Option<((Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>), bool)> {
    if q_fwd.len() < 8
        || q_rev.len() < 8
        || q_fwd.len() != qual_fwd.len()
        || q_rev.len() != qual_rev.len()
    {
        return None;
    }
    let env_pre = compute_general_envelope(src_hap, opp_hap);
    let (_, f0, f1, r0, r1) =
        if cfg.enable_8d1_sym_frag || cfg.enable_8d2_forward_quot || cfg.enable_8d3_repeat_hmm {
            best_fr_placement_stage8(
                q_fwd,
                qual_fwd,
                q_rev,
                qual_rev,
                src_hap,
                env_pre.env_start,
                env_pre.env_end_ref,
                env_pre.env_end_alt,
                MAX_READ_INDEL_TRANSPORT_BP,
                cfg,
            )?
        } else {
            best_fr_placement(q_fwd, qual_fwd, q_rev, qual_rev, src_hap)?
        };
    if f1 <= f0
        || r1 <= r0
        || f1 > src_hap.len()
        || r1 > src_hap.len()
        || (f1 - f0).abs_diff(q_fwd.len()) > MAX_READ_INDEL_TRANSPORT_BP
        || (r1 - r0).abs_diff(q_rev.len()) > MAX_READ_INDEL_TRANSPORT_BP
    {
        return None;
    }
    let geom_1a = check_common_support_1a_on_pair(
        f0,
        f1,
        r0,
        r1,
        cycle_len,
        src_hap,
        opp_hap,
        DEFAULT_ANCHOR_FLANK,
    );
    if src_hap == opp_hap {
        return Some((
            (
                q_fwd.to_vec(),
                qual_fwd.to_vec(),
                q_rev.to_vec(),
                qual_rev.to_vec(),
            ),
            geom_1a,
        ));
    }

    let env = compute_general_envelope(src_hap, opp_hap);
    let e0 = env.env_start;
    let e1_src = env.env_end_ref;
    let e1_opp = env.env_end_alt;
    let frag_len = r1 - f0;

    // Independent dual-spanning outer 5' anchor projection (`8R.2b`):
    // When `f0 <= e0 && r1 >= e1_src`, both 5' anchors reside on homologous flanks, so `opp_t0 = f0`
    // and `opp_t1 = e1_opp + (r1 - e1_src)` reflect the exact homologous physical template span!
    let (opp_t0, opp_t1) = if f0 <= e0 && r1 >= e1_src {
        let new_t0 = f0;
        let new_t1 = e1_opp + (r1 - e1_src);
        if new_t1 > opp_hap.len() || new_t1 <= new_t0 {
            return None;
        }
        (new_t0, new_t1)
    } else if f0 <= e0 {
        let new_t0 = f0;
        let new_t1 = new_t0 + frag_len;
        if new_t1 > opp_hap.len() {
            return None;
        }
        (new_t0, new_t1)
    } else if r1 >= e1_src {
        let new_t1 = e1_opp + (r1 - e1_src);
        if new_t1 > opp_hap.len() || new_t1 < frag_len {
            return None;
        }
        (new_t1 - frag_len, new_t1)
    } else {
        return None;
    };

    let eff_f_cap = cycle_len.max(q_fwd.len());
    let eff_r_cap = cycle_len.max(q_rev.len());
    let opp_f0 = opp_t0;
    let opp_f1 = opp_t1.min(opp_t0 + q_fwd.len().min(eff_f_cap));
    let opp_r1 = opp_t1;
    let opp_r0 = opp_t0.max(opp_t1.saturating_sub(q_rev.len().min(eff_r_cap)));
    if opp_f1.saturating_sub(opp_f0) < 8 || opp_r1.saturating_sub(opp_r0) < 8 {
        return None;
    }

    let transport_gapless = |src_0: usize,
                             src_1: usize,
                             obs_s: &[u8],
                             obs_q: &[u8],
                             dst_0: usize,
                             dst_1: usize|
     -> (Vec<u8>, Vec<u8>) {
        let mut s = opp_hap[dst_0..dst_1].to_vec();
        let mut q = vec![insert_qual; dst_1 - dst_0];
        for (k, dst_pos) in (dst_0..dst_1).enumerate() {
            let hom_src = if dst_pos < e0 {
                Some(dst_pos)
            } else if dst_pos >= e1_opp {
                Some(e1_src + (dst_pos - e1_opp))
            } else if (e1_src - e0) == 1 && (e1_opp - e0) == 1 && dst_pos == e0 {
                if e0 >= src_0 && e0 < src_1 {
                    q[k] = obs_q[e0 - src_0];
                }
                None
            } else {
                None
            };
            if let Some(sp) = hom_src {
                if sp >= src_0 && sp < src_1 {
                    s[k] = obs_s[sp - src_0];
                    q[k] = obs_q[sp - src_0];
                }
            }
        }
        sanitize_acgt(&mut s);
        (s, q)
    };

    let (cf_f, cf_fq) = if f1 - f0 == q_fwd.len() {
        transport_gapless(f0, f1, q_fwd, qual_fwd, opp_f0, opp_f1)
    } else {
        transport_gapped_mate_2a(
            f0,
            f1,
            q_fwd,
            qual_fwd,
            true,
            opp_f1 - opp_f0,
            opp_f0,
            src_hap,
            opp_hap,
            e0,
            e1_src,
            e1_opp,
            insert_qual,
        )?
    };
    let (cf_r, cf_rq) = if r1 - r0 == q_rev.len() {
        transport_gapless(r0, r1, q_rev, qual_rev, opp_r0, opp_r1)
    } else {
        transport_gapped_mate_2a(
            r0,
            r1,
            q_rev,
            qual_rev,
            false,
            opp_r1 - opp_r0,
            opp_r1,
            src_hap,
            opp_hap,
            e0,
            e1_src,
            e1_opp,
            insert_qual,
        )?
    };
    Some(((cf_f, cf_fq, cf_r, cf_rq), geom_1a))
}

/// `2B_shared_footprint` reduced-state constructor on `(src_hap -> opp_hap)`.
/// Returns `(reduced_obs_fr, reduced_swapped_fr, geom_1a)`.
#[allow(dead_code)]
pub(crate) fn construct_2b_shared_footprint(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    cycle_len: usize,
    insert_qual: u8,
    src_hap: &[u8],
    opp_hap: &[u8],
) -> Option<(
    (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>),
    (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>),
    bool,
)> {
    construct_2b_shared_footprint_with_cfg(
        q_fwd,
        qual_fwd,
        q_rev,
        qual_rev,
        cycle_len,
        insert_qual,
        src_hap,
        opp_hap,
        &Stage8EngineConfig::default(),
    )
}

pub(crate) fn construct_2b_shared_footprint_with_cfg(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    cycle_len: usize,
    insert_qual: u8,
    src_hap: &[u8],
    opp_hap: &[u8],
    cfg: &Stage8EngineConfig,
) -> Option<(
    (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>),
    (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>),
    bool,
)> {
    if q_fwd.len() < 8
        || q_rev.len() < 8
        || q_fwd.len() != qual_fwd.len()
        || q_rev.len() != qual_rev.len()
    {
        return None;
    }
    let env_pre = compute_general_envelope(src_hap, opp_hap);
    let (_, f0, f1, r0, r1) =
        if cfg.enable_8d1_sym_frag || cfg.enable_8d2_forward_quot || cfg.enable_8d3_repeat_hmm {
            best_fr_placement_stage8(
                q_fwd,
                qual_fwd,
                q_rev,
                qual_rev,
                src_hap,
                env_pre.env_start,
                env_pre.env_end_ref,
                env_pre.env_end_alt,
                MAX_READ_INDEL_TRANSPORT_BP,
                cfg,
            )?
        } else {
            best_fr_placement(q_fwd, qual_fwd, q_rev, qual_rev, src_hap)?
        };
    if f1 <= f0
        || r1 <= r0
        || f1 > src_hap.len()
        || r1 > src_hap.len()
        || (f1 - f0).abs_diff(q_fwd.len()) > MAX_READ_INDEL_TRANSPORT_BP
        || (r1 - r0).abs_diff(q_rev.len()) > MAX_READ_INDEL_TRANSPORT_BP
    {
        return None;
    }
    let geom_1a = check_common_support_1a_on_pair(
        f0,
        f1,
        r0,
        r1,
        cycle_len,
        src_hap,
        opp_hap,
        DEFAULT_ANCHOR_FLANK,
    );
    if src_hap == opp_hap {
        let orig = (
            q_fwd.to_vec(),
            qual_fwd.to_vec(),
            q_rev.to_vec(),
            qual_rev.to_vec(),
        );
        return Some((orig.clone(), orig, geom_1a));
    }

    // Project any gapped read (`1-5 bp` flank sequencing indel) onto `[m0..m1]` reference coordinates safely:
    let project_to_ref_span =
        |m0: usize, m1: usize, obs_s: &[u8], obs_q: &[u8]| -> Option<(Vec<u8>, Vec<u8>)> {
            if m1 - m0 == obs_s.len() {
                return Some((obs_s.to_vec(), obs_q.to_vec()));
            }
            let ops = align_mate_to_span_ops(obs_s, obs_q, &src_hap[m0..m1])?;
            let mut s_ref = src_hap[m0..m1].to_vec();
            let mut q_ref = vec![insert_qual; m1 - m0];
            for (op, q_idx, r_rel) in ops {
                if op == b'M' && r_rel < s_ref.len() && q_idx < obs_s.len() {
                    s_ref[r_rel] = obs_s[q_idx];
                    q_ref[r_rel] = obs_q[q_idx];
                }
            }
            sanitize_acgt(&mut s_ref);
            Some((s_ref, q_ref))
        };

    let (norm_f_s, norm_f_q) = project_to_ref_span(f0, f1, q_fwd, qual_fwd)?;
    let (norm_r_s, norm_r_q) = project_to_ref_span(r0, r1, q_rev, qual_rev)?;

    let env = compute_general_envelope(src_hap, opp_hap);
    let e0 = env.env_start;
    let e1_src = env.env_end_ref;
    let e1_opp = env.env_end_alt;
    let len_src = e1_src - e0;
    let len_opp = e1_opp - e0;
    let d_sh = len_opp.saturating_sub(len_src);
    let frag_len = r1 - f0;
    let is_cycle_capped = frag_len > cycle_len;

    let crop_f = if is_cycle_capped && f0 <= e0 && f1 > e1_src {
        d_sh.min((f1 - e1_src).saturating_sub(DEFAULT_ANCHOR_FLANK))
    } else {
        0
    };
    let crop_r = if is_cycle_capped && r1 >= e1_src && r0 < e0 {
        d_sh.min((e0 - r0).saturating_sub(DEFAULT_ANCHOR_FLANK))
    } else {
        0
    };

    let f_end_cropped = f1.checked_sub(crop_f)?;
    let r_start_cropped = r0.checked_add(crop_r)?;
    if f_end_cropped <= f0
        || r1 <= r_start_cropped
        || f_end_cropped - f0 < 8
        || r1 - r_start_cropped < 8
    {
        return None;
    }

    let red_f_seq = norm_f_s[..norm_f_s.len() - crop_f].to_vec();
    let mut red_f_qual = norm_f_q[..norm_f_q.len() - crop_f].to_vec();
    for pos in f0..f_end_cropped {
        if pos >= e0 && pos < e1_src {
            red_f_qual[pos - f0] = insert_qual;
        }
    }

    let red_r_seq = norm_r_s[crop_r..].to_vec();
    let mut red_r_qual = norm_r_q[crop_r..].to_vec();
    for pos in r_start_cropped..r1 {
        if pos >= e0 && pos < e1_src {
            red_r_qual[pos - r_start_cropped] = insert_qual;
        }
    }

    let map_coord_to_opp = |pos: usize, is_end: bool| -> Option<usize> {
        if pos < e0 || (pos == e0 && !is_end) {
            Some(pos)
        } else if (pos > e1_src) || (pos == e1_src && is_end) {
            let mapped = e1_opp + (pos - e1_src);
            (mapped <= opp_hap.len()).then_some(mapped)
        } else {
            None
        }
    };

    let build_swapped_mate =
        |m0: usize, m1: usize, obs_s: &[u8], obs_q: &[u8]| -> Option<(Vec<u8>, Vec<u8>)> {
            if m1 <= e0 {
                return Some((obs_s.to_vec(), obs_q.to_vec()));
            }
            if m0 >= e1_src {
                let opp_0 = map_coord_to_opp(m0, false)?;
                let opp_1 = map_coord_to_opp(m1, true)?;
                if opp_1 - opp_0 != obs_s.len() {
                    return None;
                }
                return Some((obs_s.to_vec(), obs_q.to_vec()));
            }
            if m0 <= e0 && m1 >= e1_src {
                let left_len = e0 - m0;
                let right_len = m1 - e1_src;
                let mut out_s = Vec::with_capacity(left_len + (e1_opp - e0) + right_len);
                let mut out_q = Vec::with_capacity(left_len + (e1_opp - e0) + right_len);
                out_s.extend_from_slice(&obs_s[..left_len]);
                out_q.extend_from_slice(&obs_q[..left_len]);
                out_s.extend_from_slice(&opp_hap[e0..e1_opp]);
                out_q.extend(std::iter::repeat_n(insert_qual, e1_opp - e0));
                out_s.extend_from_slice(&obs_s[obs_s.len() - right_len..]);
                out_q.extend_from_slice(&obs_q[obs_q.len() - right_len..]);
                sanitize_acgt(&mut out_s);
                return Some((out_s, out_q));
            }
            if m0 < e0 && m1 > e0 && m1 < e1_src {
                let left_len = e0 - m0;
                let into_env = (m1 - e0).min(e1_opp - e0);
                let mut out_s = obs_s[..left_len].to_vec();
                let mut out_q = obs_q[..left_len].to_vec();
                out_s.extend_from_slice(&opp_hap[e0..e0 + into_env]);
                out_q.extend(std::iter::repeat_n(insert_qual, into_env));
                sanitize_acgt(&mut out_s);
                return (out_s.len() >= 8).then_some((out_s, out_q));
            }
            if m0 > e0 && m0 < e1_src && m1 > e1_src {
                let right_len = m1 - e1_src;
                let into_env = (e1_src - m0).min(e1_opp - e0);
                let mut out_s = opp_hap[e1_opp - into_env..e1_opp].to_vec();
                let mut out_q = vec![insert_qual; into_env];
                out_s.extend_from_slice(&obs_s[obs_s.len() - right_len..]);
                out_q.extend_from_slice(&obs_q[obs_q.len() - right_len..]);
                sanitize_acgt(&mut out_s);
                return (out_s.len() >= 8).then_some((out_s, out_q));
            }
            None
        };

    let (opp_f_s, opp_f_q) = build_swapped_mate(f0, f_end_cropped, &red_f_seq, &red_f_qual)?;
    let (opp_r_s, opp_r_q) = build_swapped_mate(r_start_cropped, r1, &red_r_seq, &red_r_qual)?;

    Some((
        (red_f_seq, red_f_qual, red_r_seq, red_r_qual),
        (opp_f_s, opp_f_q, opp_r_s, opp_r_q),
        geom_1a,
    ))
}

fn fr_to_illumina_pair(
    r1_is_fwd: bool,
    f_seq: Vec<u8>,
    f_qual: Vec<u8>,
    r_seq_genomic: Vec<u8>,
    mut r_qual_genomic: Vec<u8>,
) -> EmittedFastqPair {
    let r_rc = revcomp(&r_seq_genomic);
    r_qual_genomic.reverse();
    if r1_is_fwd {
        EmittedFastqPair {
            r1_seq: f_seq,
            r1_qual: f_qual,
            r2_seq: r_rc,
            r2_qual: r_qual_genomic,
        }
    } else {
        EmittedFastqPair {
            r1_seq: r_rc,
            r1_qual: r_qual_genomic,
            r2_seq: f_seq,
            r2_qual: f_qual,
        }
    }
}

/// Infers inward FR orientation (`r1_is_fwd`) and approximate `[lo_h, hi_h)` on the cluster reference.
pub(crate) fn infer_fragment_orientation_on_cluster(
    cluster: &CliClusterSpec,
    r1_seq: &[u8],
    r1_qual: &[u8],
    r2_seq: &[u8],
    r2_qual: &[u8],
) -> (bool, usize, usize) {
    let r2_rc = revcomp(r2_seq);
    let mut r2_rq = r2_qual.to_vec();
    r2_rq.reverse();
    let r1_rc = revcomp(r1_seq);
    let mut r1_rq = r1_qual.to_vec();
    r1_rq.reverse();

    // Build two biological donor chromosomes over the cluster to orient even across large indels:
    let full_end0 = cluster.window_start0 + cluster.full_reference.len();
    let al_hap0: Vec<u8> = cluster.sites.iter().map(|s| s.donor_gt[0]).collect();
    let al_hap1: Vec<u8> = cluster.sites.iter().map(|s| s.donor_gt[1]).collect();
    let hap0 = crate::active_dag::materialize_subwindow_sequence(
        &cluster.full_reference,
        cluster.window_start0,
        cluster.window_start0,
        full_end0,
        &cluster.sites,
        &al_hap0,
        iupac_union_byte,
    );
    let hap1 = crate::active_dag::materialize_subwindow_sequence(
        &cluster.full_reference,
        cluster.window_start0,
        cluster.window_start0,
        full_end0,
        &cluster.sites,
        &al_hap1,
        iupac_union_byte,
    );

    let score_orient =
        |qf: &[u8], qfq: &[u8], qr: &[u8], qrq: &[u8], hap: &[u8]| -> Option<(f64, usize, usize)> {
            let m = hap.len();
            let (_, fs) = free_end_viterbi_spans_localized_fast(qf, qfq, hap, 0, m);
            let (_, rs) = free_end_viterbi_spans_localized_fast(qr, qrq, hap, 0, m);
            let mut best: Option<(f64, usize, usize)> = None;
            for &(sf, f0, _, f1) in &fs {
                for &(sr, _, r0, r1) in &rs {
                    if f1 <= r1
                        && f0 <= r0
                        && (MIN_PROPER_SPAN_BP..=MAX_PROPER_SPAN_BP).contains(&(r1 - f0))
                        && best.is_none_or(|b| sf + sr > b.0)
                    {
                        best = Some((sf + sr, f0, r1));
                    }
                }
            }
            best
        };

    let ub_orient = |qf: &[u8], qfq: &[u8], qr: &[u8], qrq: &[u8], hap: &[u8]| -> f64 {
        let ef = myers_semiglobal_min_edits(qf, hap);
        let er = myers_semiglobal_min_edits(qr, hap);
        viterbi_mate_upper_bound(qfq, ef) + viterbi_mate_upper_bound(qrq, er)
    };
    let ub_fr = ub_orient(r1_seq, r1_qual, &r2_rc, &r2_rq, &hap0)
        .max(ub_orient(r1_seq, r1_qual, &r2_rc, &r2_rq, &hap1));
    let ub_rf = ub_orient(r2_seq, r2_qual, &r1_rc, &r1_rq, &hap0)
        .max(ub_orient(r2_seq, r2_qual, &r1_rc, &r1_rq, &hap1));

    let (best_fr, best_rf) = if ub_fr >= ub_rf {
        let fr = score_orient(r1_seq, r1_qual, &r2_rc, &r2_rq, &hap0)
            .into_iter()
            .chain(score_orient(r1_seq, r1_qual, &r2_rc, &r2_rq, &hap1))
            .max_by(|a, b| a.0.total_cmp(&b.0));
        let rf = if fr.is_some_and(|a| ub_rf <= a.0) {
            None
        } else {
            score_orient(r2_seq, r2_qual, &r1_rc, &r1_rq, &hap0)
                .into_iter()
                .chain(score_orient(r2_seq, r2_qual, &r1_rc, &r1_rq, &hap1))
                .max_by(|a, b| a.0.total_cmp(&b.0))
        };
        (fr, rf)
    } else {
        let rf = score_orient(r2_seq, r2_qual, &r1_rc, &r1_rq, &hap0)
            .into_iter()
            .chain(score_orient(r2_seq, r2_qual, &r1_rc, &r1_rq, &hap1))
            .max_by(|a, b| a.0.total_cmp(&b.0));
        let fr = if rf.is_some_and(|b| ub_fr < b.0) {
            None
        } else {
            score_orient(r1_seq, r1_qual, &r2_rc, &r2_rq, &hap0)
                .into_iter()
                .chain(score_orient(r1_seq, r1_qual, &r2_rc, &r2_rq, &hap1))
                .max_by(|a, b| a.0.total_cmp(&b.0))
        };
        (fr, rf)
    };

    match (best_fr, best_rf) {
        (Some(a), Some(b)) => {
            if a.0 >= b.0 {
                (true, a.1, a.2)
            } else {
                (false, b.1, b.2)
            }
        }
        (Some(a), None) => (true, a.1, a.2),
        (None, Some(b)) => (false, b.1, b.2),
        (None, None) => (true, 0, cluster.full_reference.len()),
    }
}

pub(crate) fn active_bounds_for_focal(
    cluster: &CliClusterSpec,
    focal_site_idx: usize,
    approx_lo_h: usize,
    approx_hi_h: usize,
) -> (usize, usize) {
    let full_end0 = cluster.window_start0 + cluster.full_reference.len();
    let focal_site = &cluster.sites[focal_site_idx];
    let mut lo0 = (cluster.window_start0 + approx_lo_h)
        .min(focal_site.pos0)
        .saturating_sub(ACTIVE_SUBWINDOW_PAD_BP)
        .max(cluster.window_start0);
    let mut hi0 = (cluster.window_start0 + approx_hi_h + 64)
        .max(focal_site.pos0 + focal_site.ref_len())
        .saturating_add(ACTIVE_SUBWINDOW_PAD_BP)
        .min(full_end0);
    for s in &cluster.sites {
        let stop = s.pos0 + s.ref_len();
        if s.pos0 < lo0 && stop > lo0 {
            lo0 = s.pos0;
        }
        if s.pos0 < hi0 && stop > hi0 {
            hi0 = stop;
        }
    }
    (lo0, hi0)
}

/// Single-end orientation inference (`is_fwd`, `approx_lo_h`, `approx_hi_h`) on donor cluster haplotypes.
fn infer_single_end_orientation_on_cluster(
    cluster: &CliClusterSpec,
    r1_seq: &[u8],
    r1_qual: &[u8],
) -> (bool, usize, usize) {
    let r1_rc = revcomp(r1_seq);
    let mut r1_rq = r1_qual.to_vec();
    r1_rq.reverse();

    let full_end0 = cluster.window_start0 + cluster.full_reference.len();
    let al_hap0: Vec<u8> = cluster.sites.iter().map(|s| s.donor_gt[0]).collect();
    let al_hap1: Vec<u8> = cluster.sites.iter().map(|s| s.donor_gt[1]).collect();
    let hap0 = crate::active_dag::materialize_subwindow_sequence(
        &cluster.full_reference,
        cluster.window_start0,
        cluster.window_start0,
        full_end0,
        &cluster.sites,
        &al_hap0,
        iupac_union_byte,
    );
    let hap1 = crate::active_dag::materialize_subwindow_sequence(
        &cluster.full_reference,
        cluster.window_start0,
        cluster.window_start0,
        full_end0,
        &cluster.sites,
        &al_hap1,
        iupac_union_byte,
    );

    let best_on = |q: &[u8], qq: &[u8], hap: &[u8]| -> Option<(f64, usize, usize)> {
        let (_, spans) = free_end_viterbi_spans_localized_fast(q, qq, hap, 0, hap.len());
        let mut best: Option<(f64, usize, usize)> = None;
        for &(sc, m0_min, _, m1) in &spans {
            if best.is_none_or(|b| sc > b.0) {
                best = Some((sc, m0_min, m1));
            }
        }
        best
    };

    let best_fwd = best_on(r1_seq, r1_qual, &hap0)
        .into_iter()
        .chain(best_on(r1_seq, r1_qual, &hap1))
        .max_by(|a, b| a.0.total_cmp(&b.0));
    let best_rev = best_on(&r1_rc, &r1_rq, &hap0)
        .into_iter()
        .chain(best_on(&r1_rc, &r1_rq, &hap1))
        .max_by(|a, b| a.0.total_cmp(&b.0));

    match (best_fwd, best_rev) {
        (Some(a), Some(b)) => {
            if a.0 >= b.0 {
                (true, a.1, a.2)
            } else {
                (false, b.1, b.2)
            }
        }
        (Some(a), None) => (true, a.1, a.2),
        (None, Some(b)) => (false, b.1, b.2),
        (None, None) => (true, 0, cluster.full_reference.len()),
    }
}

fn best_single_mate_placement(
    q_se: &[u8],
    qual_se: &[u8],
    hap: &[u8],
) -> Option<(f64, usize, usize)> {
    let (_, spans) = free_end_viterbi_spans_localized_fast(q_se, qual_se, hap, 0, hap.len());
    let mut best: Option<(f64, usize, usize)> = None;
    for &(sc, m0_min, m0_max, m1) in &spans {
        if m0_min != m0_max {
            continue;
        }
        if best.is_none_or(|b| sc > b.0) {
            best = Some((sc, m0_min, m1));
        }
    }
    best
}

fn score_single_mate_on_hap(q_se: &[u8], qual_se: &[u8], hap: &[u8]) -> f64 {
    let (sc, _) = free_end_viterbi_spans_localized_fast(q_se, qual_se, hap, 0, hap.len());
    sc
}

fn score_single_mate_on_decoy(
    q_se: &[u8],
    qual_se: &[u8],
    dec: &[u8],
    is_unidir: bool,
    cutoff_nats: f64,
) -> f64 {
    let bnd = PrecomputedMateBound::new(q_se, qual_se);
    let mut best = f64::NEG_INFINITY;
    let ed_f = bnd.min_edits(dec);
    if !cutoff_nats.is_finite() || bnd.upper_bound_for_edits(ed_f) >= cutoff_nats - 1e-9 {
        best = best.max(score_single_mate_on_hap(q_se, qual_se, dec));
    }
    if is_unidir {
        let rc_dec = revcomp(dec);
        let eff_cut = cutoff_nats.max(best);
        let ed_r = bnd.min_edits(&rc_dec);
        if !eff_cut.is_finite() || bnd.upper_bound_for_edits(ed_r) >= eff_cut - 1e-9 {
            best = best.max(score_single_mate_on_hap(q_se, qual_se, &rc_dec));
        }
    }
    best
}

fn check_common_support_1a_single_end(
    m0: usize,
    m1: usize,
    is_fwd: bool,
    src_hap: &[u8],
    opp_hap: &[u8],
    anchor_flank: usize,
) -> bool {
    if src_hap == opp_hap {
        return false;
    }
    let env = compute_general_envelope(src_hap, opp_hap);
    let e0 = env.env_start;
    let e1_src = env.env_end_ref;
    let e1_opp = env.env_end_alt;
    let len_src = e1_src - e0;
    let len_opp = e1_opp - e0;
    if len_src == 1 && len_opp == 1 {
        return m0 <= e0 && m1 > e0;
    }
    if (m0 >= e0 && m0 <= e1_src) || (m1 >= e0 && m1 <= e1_src) {
        return false;
    }
    let d_sh = len_opp.saturating_sub(len_src);
    if is_fwd {
        m0 + anchor_flank <= e0 && m1 >= e1_src + anchor_flank + d_sh
    } else {
        m1 >= e1_src + anchor_flank && m0 + anchor_flank + d_sh <= e0
    }
}

/// Single-end `2A_twin5p` counterfactual constructor: preserves the read's true 5' anchor
/// (`m0` for forward reads, `m1` for reverse-strand reads) and fixed cycle length `L`.
fn construct_2a_twin5p_single_end(
    q_se: &[u8],
    qual_se: &[u8],
    is_fwd: bool,
    cycle_len: usize,
    insert_qual: u8,
    src_hap: &[u8],
    opp_hap: &[u8],
) -> Option<((Vec<u8>, Vec<u8>), bool)> {
    if q_se.len() < 8 || q_se.len() != qual_se.len() {
        return None;
    }
    let (_, m0, m1) = best_single_mate_placement(q_se, qual_se, src_hap)?;
    if m1 <= m0
        || m1 > src_hap.len()
        || (m1 - m0).abs_diff(q_se.len()) > MAX_READ_INDEL_TRANSPORT_BP
    {
        return None;
    }
    let geom_1a =
        check_common_support_1a_single_end(m0, m1, is_fwd, src_hap, opp_hap, DEFAULT_ANCHOR_FLANK);
    if src_hap == opp_hap {
        return Some(((q_se.to_vec(), qual_se.to_vec()), geom_1a));
    }

    let env = compute_general_envelope(src_hap, opp_hap);
    let e0 = env.env_start;
    let e1_src = env.env_end_ref;
    let e1_opp = env.env_end_alt;
    let target_len = q_se.len().min(cycle_len.max(q_se.len()));

    let (opp_0, opp_1) = if is_fwd {
        let opp_anchor = if m0 <= e0 {
            m0
        } else if m0 >= e1_src {
            e1_opp + (m0 - e1_src)
        } else {
            return None;
        };
        let end = opp_anchor + target_len;
        if end > opp_hap.len() {
            return None;
        }
        (opp_anchor, end)
    } else {
        let opp_anchor = if m1 >= e1_src {
            e1_opp + (m1 - e1_src)
        } else if m1 <= e0 {
            m1
        } else {
            return None;
        };
        if opp_anchor > opp_hap.len() || opp_anchor < target_len {
            return None;
        }
        (opp_anchor - target_len, opp_anchor)
    };
    if opp_1.saturating_sub(opp_0) < 8 {
        return None;
    }

    let (cf_s, cf_q) = if m1 - m0 == q_se.len() {
        let mut s = opp_hap[opp_0..opp_1].to_vec();
        let mut q = vec![insert_qual; opp_1 - opp_0];
        for (k, dst_pos) in (opp_0..opp_1).enumerate() {
            let hom_src = if dst_pos < e0 {
                Some(dst_pos)
            } else if dst_pos >= e1_opp {
                Some(e1_src + (dst_pos - e1_opp))
            } else if (e1_src - e0) == 1 && (e1_opp - e0) == 1 && dst_pos == e0 {
                if e0 >= m0 && e0 < m1 {
                    q[k] = qual_se[e0 - m0];
                }
                None
            } else {
                None
            };
            if let Some(sp) = hom_src {
                if sp >= m0 && sp < m1 {
                    s[k] = q_se[sp - m0];
                    q[k] = qual_se[sp - m0];
                }
            }
        }
        sanitize_acgt(&mut s);
        (s, q)
    } else {
        transport_gapped_mate_2a(
            m0,
            m1,
            q_se,
            qual_se,
            is_fwd,
            opp_1 - opp_0,
            if is_fwd { opp_0 } else { opp_1 },
            src_hap,
            opp_hap,
            e0,
            e1_src,
            e1_opp,
            insert_qual,
        )?
    };
    Some(((cf_s, cf_q), geom_1a))
}

fn single_end_to_illumina_query(
    is_fwd: bool,
    seq_genomic: Vec<u8>,
    mut qual_genomic: Vec<u8>,
) -> EmittedFastqPair {
    if is_fwd {
        EmittedFastqPair {
            r1_seq: seq_genomic,
            r1_qual: qual_genomic,
            r2_seq: Vec::new(),
            r2_qual: Vec::new(),
        }
    } else {
        let rc = revcomp(&seq_genomic);
        qual_genomic.reverse();
        EmittedFastqPair {
            r1_seq: rc,
            r1_qual: qual_genomic,
            r2_seq: Vec::new(),
            r2_qual: Vec::new(),
        }
    }
}

fn prepare_single_end_fragment_queries(
    cluster: &CliClusterSpec,
    frag: &CliFragmentPrepInput,
    _constructor: CliIndelConstructor,
    insert_qual: u8,
) -> Vec<EmittedFastqPair> {
    let (is_fwd, approx_lo_h, approx_hi_h) =
        infer_single_end_orientation_on_cluster(cluster, &frag.r1_seq, &frag.r1_qual);
    let r1_rc = revcomp(&frag.r1_seq);
    let mut r1_rq = frag.r1_qual.clone();
    r1_rq.reverse();
    let (q_se, qual_se) = if is_fwd {
        (&frag.r1_seq[..], &frag.r1_qual[..])
    } else {
        (&r1_rc[..], &r1_rq[..])
    };

    let mut unique_queries: BTreeSet<EmittedFastqPair> = BTreeSet::new();
    let mut score_cache: FxHashMap<Vec<u8>, f64> = FxHashMap::default();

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
            let s0 = *score_cache
                .entry(p.seq_slot0.clone())
                .or_insert_with(|| score_single_mate_on_hap(q_se, qual_se, &p.seq_slot0));
            let s1 = *score_cache
                .entry(p.seq_slot1.clone())
                .or_insert_with(|| score_single_mate_on_hap(q_se, qual_se, &p.seq_slot1));
            max_obs = max_obs.max(s0).max(s1);
            pair_scores.push((s0, s1));
        }
        if !max_obs.is_finite() {
            continue;
        }
        let mut max_s0 = f64::NEG_INFINITY;
        let mut max_s1 = f64::NEG_INFINITY;
        for &(s0, s1) in &pair_scores {
            max_s0 = max_s0.max(s0);
            max_s1 = max_s1.max(s1);
        }
        for (p, &(s0, s1)) in bg_pairs.iter().zip(pair_scores.iter()) {
            if s0.max(s1) < max_obs - LN_1000 || p.seq_slot0 == p.seq_slot1 {
                continue;
            }
            let mut dirs: Vec<(&[u8], &[u8])> = Vec::with_capacity(2);
            if s1.is_finite() && s1 >= max_s1 - LN_1000 && s1 >= max_obs - LN_1000 {
                dirs.push((&p.seq_slot1[..], &p.seq_slot0[..]));
            }
            if s0.is_finite() && s0 >= max_s0 - LN_1000 && s0 >= max_obs - LN_1000 {
                dirs.push((&p.seq_slot0[..], &p.seq_slot1[..]));
            }
            for (src_hap, opp_hap) in dirs {
                if let Some(((cf_s, cf_q), _)) = construct_2a_twin5p_single_end(
                    q_se,
                    qual_se,
                    is_fwd,
                    frag.cycle_len,
                    insert_qual,
                    src_hap,
                    opp_hap,
                ) {
                    unique_queries.insert(single_end_to_illumina_query(is_fwd, cf_s, cf_q));
                }
            }
        }
    }
    unique_queries.into_iter().collect()
}

fn evaluate_single_end_fragment_on_cluster(
    cluster: &CliClusterSpec,
    frag: &CliFragmentEvalInput,
    _constructor: CliIndelConstructor,
    bg_policy: CliBackgroundPolicy,
    insert_qual: u8,
) -> Vec<FocalTargetVerdict> {
    if frag.mapper_search_incomplete {
        return cluster
            .focal_targets
            .iter()
            .map(|(_, lid)| FocalTargetVerdict {
                locus_id: lid.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "mapper_search_incomplete",
                log_odds_alt_vs_ref: 0.0,
                min_competitor_margin_nats: f64::NEG_INFINITY,
                best_ref_score: f64::NEG_INFINITY,
                best_alt_score: f64::NEG_INFINITY,
                best_obs_decoy_score: f64::NEG_INFINITY,
                best_cf_decoy_score: f64::NEG_INFINITY,
                distinct_queries: 0,
                active_dag_paths: 0,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: 0.0,
            })
            .collect();
    }

    let (is_fwd, approx_lo_h, approx_hi_h) =
        infer_single_end_orientation_on_cluster(cluster, &frag.r1_seq, &frag.r1_qual);
    let r1_rc = revcomp(&frag.r1_seq);
    let mut r1_rq = frag.r1_qual.clone();
    r1_rq.reverse();
    let (q_se, qual_se) = if is_fwd {
        (&frag.r1_seq[..], &frag.r1_qual[..])
    } else {
        (&r1_rc[..], &r1_rq[..])
    };

    let mut obs_score_cache: FxHashMap<Vec<u8>, f64> = FxHashMap::default();
    let mut verdicts = Vec::with_capacity(cluster.focal_targets.len());

    for &(focal_idx, ref locus_id) in &cluster.focal_targets {
        let focal_site = &cluster.sites[focal_idx];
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
        let active_dag_paths = 2 * bg_pairs.len();

        let mut pair_scores: Vec<(f64, f64)> = Vec::with_capacity(bg_pairs.len());
        let mut max_obs_target = f64::NEG_INFINITY;
        for p in &bg_pairs {
            let s0 = *obs_score_cache
                .entry(p.seq_slot0.clone())
                .or_insert_with(|| score_single_mate_on_hap(q_se, qual_se, &p.seq_slot0));
            let s1 = *obs_score_cache
                .entry(p.seq_slot1.clone())
                .or_insert_with(|| score_single_mate_on_hap(q_se, qual_se, &p.seq_slot1));
            max_obs_target = max_obs_target.max(s0).max(s1);
            pair_scores.push((s0, s1));
        }

        if !max_obs_target.is_finite() {
            verdicts.push(FocalTargetVerdict {
                locus_id: locus_id.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "unplaceable_on_donor_paths",
                log_odds_alt_vs_ref: 0.0,
                min_competitor_margin_nats: f64::NEG_INFINITY,
                best_ref_score: f64::NEG_INFINITY,
                best_alt_score: f64::NEG_INFINITY,
                best_obs_decoy_score: f64::NEG_INFINITY,
                best_cf_decoy_score: f64::NEG_INFINITY,
                distinct_queries: 0,
                active_dag_paths,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: 0.0,
            });
            continue;
        }

        let (call_slot_opt, log_odds_s1_vs_s0, best_idx): (Option<u8>, f64, usize) = match bg_policy
        {
            CliBackgroundPolicy::Marginalized => {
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
                let lo = logsumexp_weighted(&terms1) - logsumexp_weighted(&terms0);
                let win_slot = if lo >= LN_100 {
                    Some(1_u8)
                } else if lo <= -LN_100 {
                    Some(0_u8)
                } else {
                    None
                };
                let b_idx = pair_scores
                    .iter()
                    .enumerate()
                    .max_by(|(_, a), (_, b)| a.0.max(a.1).total_cmp(&b.0.max(b.1)))
                    .map(|(i, _)| i)
                    .unwrap_or(0);
                (win_slot, lo, b_idx)
            }
            CliBackgroundPolicy::Maximized => {
                let mut l0 = f64::NEG_INFINITY;
                let mut l1 = f64::NEG_INFINITY;
                let mut b_idx = 0;
                let mut b_max = f64::NEG_INFINITY;
                for (i, &(s0, s1)) in pair_scores.iter().enumerate() {
                    l0 = l0.max(s0);
                    l1 = l1.max(s1);
                    let m = s0.max(s1);
                    if m > b_max {
                        b_max = m;
                        b_idx = i;
                    }
                }
                let lo = l1 - l0;
                let win_slot = if lo >= LN_100 {
                    Some(1_u8)
                } else if lo <= -LN_100 {
                    Some(0_u8)
                } else {
                    None
                };
                (win_slot, lo, b_idx)
            }
            CliBackgroundPolicy::RobustAgreement => {
                let mut agree_slot: Option<u8> = None;
                let mut min_abs_lo = f64::INFINITY;
                let mut signed_lo = 0.0;
                let mut disagreed = false;
                let mut b_idx = 0;
                let mut b_max = f64::NEG_INFINITY;
                for (i, &(s0, s1)) in pair_scores.iter().enumerate() {
                    let m = s0.max(s1);
                    if m > b_max {
                        b_max = m;
                        b_idx = i;
                    }
                    let lo_i = s1 - s0;
                    if m < max_obs_target - LN_100 && pair_scores.len() > 1 {
                        continue;
                    }
                    let slot_i = if lo_i >= LN_100 {
                        Some(1_u8)
                    } else if lo_i <= -LN_100 {
                        Some(0_u8)
                    } else {
                        None
                    };
                    match (agree_slot, slot_i) {
                        (_, None) => {
                            disagreed = true;
                            break;
                        }
                        (None, Some(sl)) => {
                            agree_slot = Some(sl);
                            min_abs_lo = lo_i.abs();
                            signed_lo = lo_i;
                        }
                        (Some(prev), Some(sl)) if prev == sl => {
                            if lo_i.abs() < min_abs_lo {
                                min_abs_lo = lo_i.abs();
                                signed_lo = lo_i;
                            }
                        }
                        _ => {
                            disagreed = true;
                            break;
                        }
                    }
                }
                if disagreed {
                    (None, 0.0, b_idx)
                } else {
                    (agree_slot, signed_lo, b_idx)
                }
            }
        };

        let slot0_is_ref = focal_site.donor_gt[0] == 0;
        let log_odds_alt_vs_ref = if slot0_is_ref {
            log_odds_s1_vs_s0
        } else {
            -log_odds_s1_vs_s0
        };
        let (best_ref_score, best_alt_score) = if slot0_is_ref {
            (pair_scores[best_idx].0, pair_scores[best_idx].1)
        } else {
            (pair_scores[best_idx].1, pair_scores[best_idx].0)
        };

        let Some(win_slot) = call_slot_opt else {
            verdicts.push(FocalTargetVerdict {
                locus_id: locus_id.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "insufficient_focal_allele_margin",
                log_odds_alt_vs_ref,
                min_competitor_margin_nats: 0.0,
                best_ref_score,
                best_alt_score,
                best_obs_decoy_score: f64::NEG_INFINITY,
                best_cf_decoy_score: f64::NEG_INFINITY,
                distinct_queries: 0,
                active_dag_paths,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: 0.0,
            });
            continue;
        };

        let indices_to_check: Vec<usize> = match bg_policy {
            CliBackgroundPolicy::Marginalized => {
                let win_max_sc = pair_scores
                    .iter()
                    .map(|&(s0, s1)| if win_slot == 0 { s0 } else { s1 })
                    .fold(f64::NEG_INFINITY, f64::max);
                let mut cred_ranked: Vec<(usize, f64)> = pair_scores
                    .iter()
                    .enumerate()
                    .map(|(i, &(s0, s1))| (i, if win_slot == 0 { s0 } else { s1 }))
                    .filter(|&(_, sc)| sc.is_finite() && sc >= win_max_sc - LN_1000)
                    .collect();
                cred_ranked.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
                cred_ranked.truncate(MAX_CREDIBLE_BG_CHECK);
                if cred_ranked.is_empty() {
                    vec![best_idx]
                } else {
                    cred_ranked.into_iter().map(|(i, _)| i).collect()
                }
            }
            CliBackgroundPolicy::Maximized => vec![best_idx],
            CliBackgroundPolicy::RobustAgreement => pair_scores
                .iter()
                .enumerate()
                .filter(|&(_, &(s0, s1))| s0.max(s1) >= max_obs_target - LN_100)
                .map(|(i, _)| i)
                .collect(),
        };
        let min_req_obs_score = indices_to_check
            .iter()
            .map(|&i| {
                if win_slot == 0 {
                    pair_scores[i].0
                } else {
                    pair_scores[i].1
                }
            })
            .fold(f64::INFINITY, f64::min);

        let obs_cutoff = if min_req_obs_score.is_finite() {
            min_req_obs_score - LN_100 - 1.0
        } else {
            max_obs_target - LN_100 - 1.0
        };
        let mut best_obs_decoy = f64::NEG_INFINITY;
        for dec in &frag.decoy_windows {
            let sd = score_single_mate_on_decoy(
                q_se,
                qual_se,
                dec,
                frag.decoy_windows_are_unidirectional,
                obs_cutoff,
            );
            best_obs_decoy = best_obs_decoy.max(sd);
        }
        let obs_dec_margin = if !min_req_obs_score.is_finite() {
            f64::NEG_INFINITY
        } else if best_obs_decoy.is_finite() {
            min_req_obs_score - best_obs_decoy
        } else {
            f64::INFINITY
        };
        if obs_dec_margin < LN_100 {
            verdicts.push(FocalTargetVerdict {
                locus_id: locus_id.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "observed_decoy_competition",
                log_odds_alt_vs_ref,
                min_competitor_margin_nats: obs_dec_margin,
                best_ref_score,
                best_alt_score,
                best_obs_decoy_score: best_obs_decoy,
                best_cf_decoy_score: f64::NEG_INFINITY,
                distinct_queries: 0,
                active_dag_paths,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: 0.0,
            });
            continue;
        }

        let mut distinct_queries = 0_usize;
        let mut min_cf_margin = obs_dec_margin;
        let mut max_cf_decoy_score = f64::NEG_INFINITY;
        let mut all_cf_ok = true;
        let mut all_1a_ok = true;

        for idx_b in indices_to_check {
            let p = &bg_pairs[idx_b];
            let (src_hap, opp_hap) = if win_slot == 0 {
                (&p.seq_slot0[..], &p.seq_slot1[..])
            } else {
                (&p.seq_slot1[..], &p.seq_slot0[..])
            };
            let Some(((cf_s, cf_q), geom_1a)) = construct_2a_twin5p_single_end(
                q_se,
                qual_se,
                is_fwd,
                frag.cycle_len,
                insert_qual,
                src_hap,
                opp_hap,
            ) else {
                all_cf_ok = false;
                break;
            };
            distinct_queries += 1;
            let opp_sc = score_single_mate_on_hap(&cf_s, &cf_q, opp_hap);
            let cf_cut = if opp_sc.is_finite() {
                opp_sc - LN_100 - 1.0
            } else {
                f64::NEG_INFINITY
            };
            let mut cf_dec = f64::NEG_INFINITY;
            for dec in &frag.decoy_windows {
                let sd = score_single_mate_on_decoy(
                    &cf_s,
                    &cf_q,
                    dec,
                    frag.decoy_windows_are_unidirectional,
                    cf_cut,
                );
                cf_dec = cf_dec.max(sd);
            }
            let margin = if !opp_sc.is_finite() {
                f64::NEG_INFINITY
            } else if cf_dec.is_finite() {
                opp_sc - cf_dec
            } else {
                f64::INFINITY
            };
            min_cf_margin = min_cf_margin.min(margin);
            max_cf_decoy_score = max_cf_decoy_score.max(cf_dec);
            all_1a_ok &= geom_1a;
            if margin < LN_100 {
                all_cf_ok = false;
                break;
            }
        }

        let call_str = if (win_slot == 0 && slot0_is_ref) || (win_slot == 1 && !slot0_is_ref) {
            "REF"
        } else {
            "ALT"
        };
        verdicts.push(FocalTargetVerdict {
            locus_id: locus_id.clone(),
            accepted_1b: all_cf_ok,
            accepted_1a: all_cf_ok && all_1a_ok,
            call: if all_cf_ok { call_str } else { "UNRESOLVED" },
            reason: if all_cf_ok {
                "accepted_1b_single_end"
            } else if min_cf_margin < LN_100 {
                "counterfactual_decoy_competition"
            } else {
                "counterfactual_construction_failed"
            },
            log_odds_alt_vs_ref,
            min_competitor_margin_nats: min_cf_margin,
            best_ref_score,
            best_alt_score,
            best_obs_decoy_score: best_obs_decoy,
            best_cf_decoy_score: max_cf_decoy_score,
            distinct_queries,
            active_dag_paths,
            haplotype_inferred_accepted: false,
            haplotype_inferred_call: "UNRESOLVED",
            haplotype_inferred_log_odds: 0.0,
        });
    }
    verdicts
}

/// Generates deduplicated counterfactual FASTQ read pairs for one fragment across all focal indels in `cluster`.
#[allow(dead_code)]
pub fn prepare_fragment_queries(
    cluster: &CliClusterSpec,
    frag: &CliFragmentPrepInput,
    constructor: CliIndelConstructor,
    insert_qual: u8,
) -> Vec<EmittedFastqPair> {
    let default_cfg = Stage8EngineConfig::default();
    prepare_fragment_queries_with_config(cluster, frag, constructor, insert_qual, &default_cfg)
}

pub fn prepare_fragment_queries_with_config(
    cluster: &CliClusterSpec,
    frag: &CliFragmentPrepInput,
    constructor: CliIndelConstructor,
    insert_qual: u8,
    cfg: &Stage8EngineConfig,
) -> Vec<EmittedFastqPair> {
    if frag.r2_seq.is_empty() {
        return prepare_single_end_fragment_queries(cluster, frag, constructor, insert_qual);
    }
    let use_s8_scorer =
        cfg.enable_8d1_sym_frag || cfg.enable_8d2_forward_quot || cfg.enable_8d3_repeat_hmm;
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

    let mut unique_queries: BTreeSet<EmittedFastqPair> = BTreeSet::new();
    let mut score_cache: FxHashMap<Vec<u8>, f64> = FxHashMap::default();
    let mut mate_slice_cache = FragmentMateSliceCache::new();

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
            let (s0, s1) = if use_s8_scorer {
                let env_p = compute_general_envelope(&p.seq_slot0, &p.seq_slot1);
                let sc0 = score_target_haplotype_stage8(
                    q_fwd,
                    qual_fwd,
                    q_rev,
                    qual_rev,
                    &p.seq_slot0,
                    &p.seq_slot1,
                    env_p.env_start,
                    env_p.env_end_ref,
                    env_p.env_end_alt,
                    cfg,
                )
                .score;
                let sc1 = score_target_haplotype_stage8(
                    q_fwd,
                    qual_fwd,
                    q_rev,
                    qual_rev,
                    &p.seq_slot1,
                    &p.seq_slot0,
                    env_p.env_start,
                    env_p.env_end_alt,
                    env_p.env_end_ref,
                    cfg,
                )
                .score;
                (sc0, sc1)
            } else {
                let sc0 = if let Some(&cached) = score_cache.get(p.seq_slot0.as_slice()) {
                    cached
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
                    score_cache.insert(p.seq_slot0.clone(), v);
                    v
                };
                let sc1 = if let Some(&cached) = score_cache.get(p.seq_slot1.as_slice()) {
                    cached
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
                    score_cache.insert(p.seq_slot1.clone(), v);
                    v
                };
                (sc0, sc1)
            };
            max_obs = max_obs.max(s0).max(s1);
            pair_scores.push((s0, s1));
        }
        if !max_obs.is_finite() {
            continue;
        }

        let mut max_s0 = f64::NEG_INFINITY;
        let mut max_s1 = f64::NEG_INFINITY;
        for &(s0, s1) in &pair_scores {
            max_s0 = max_s0.max(s0);
            max_s1 = max_s1.max(s1);
        }

        for (p, &(s0, s1)) in bg_pairs.iter().zip(pair_scores.iter()) {
            let best_b = s0.max(s1);
            if best_b < max_obs - LN_1000 {
                continue;
            }
            if p.seq_slot0 == p.seq_slot1 {
                continue;
            }
            let mut dirs: Vec<(&[u8], &[u8])> = Vec::with_capacity(2);
            if s1.is_finite() && s1 >= max_s1 - LN_1000 && s1 >= max_obs - LN_1000 {
                dirs.push((&p.seq_slot1[..], &p.seq_slot0[..]));
            }
            if s0.is_finite() && s0 >= max_s0 - LN_1000 && s0 >= max_obs - LN_1000 {
                dirs.push((&p.seq_slot0[..], &p.seq_slot1[..]));
            }
            for (src_hap, opp_hap) in dirs {
                match constructor {
                    CliIndelConstructor::Twin5p => {
                        if let Some(((cf_f, cf_fq, cf_r, cf_rq), _)) = construct_2a_twin5p_with_cfg(
                            q_fwd,
                            qual_fwd,
                            q_rev,
                            qual_rev,
                            frag.cycle_len,
                            insert_qual,
                            src_hap,
                            opp_hap,
                            cfg,
                        ) {
                            unique_queries
                                .insert(fr_to_illumina_pair(r1_is_fwd, cf_f, cf_fq, cf_r, cf_rq));
                        }
                    }
                    CliIndelConstructor::SharedFootprint => {
                        if let Some((
                            (red_f, red_fq, red_r, red_rq),
                            (cf_f, cf_fq, cf_r, cf_rq),
                            _,
                        )) = construct_2b_shared_footprint_with_cfg(
                            q_fwd,
                            qual_fwd,
                            q_rev,
                            qual_rev,
                            frag.cycle_len,
                            insert_qual,
                            src_hap,
                            opp_hap,
                            cfg,
                        ) {
                            let red_differs = if cfg.enable_9c2_focal_distal_partition {
                                red_f.as_slice() != q_fwd || red_r.as_slice() != q_rev
                            } else {
                                red_f.len() != q_fwd.len() || red_r.len() != q_rev.len()
                            };
                            if red_differs {
                                unique_queries.insert(fr_to_illumina_pair(
                                    r1_is_fwd, red_f, red_fq, red_r, red_rq,
                                ));
                            }
                            unique_queries
                                .insert(fr_to_illumina_pair(r1_is_fwd, cf_f, cf_fq, cf_r, cf_rq));
                        }
                    }
                }
            }
        }
    }

    unique_queries.into_iter().collect()
}

/// Evaluates one fragment across all focal target indels in `cluster`, returning both `1B` and nested `1A` verdicts.
#[allow(dead_code)]
pub fn evaluate_fragment_on_cluster(
    cluster: &CliClusterSpec,
    frag: &CliFragmentEvalInput,
    constructor: CliIndelConstructor,
    bg_policy: CliBackgroundPolicy,
    insert_qual: u8,
) -> Vec<FocalTargetVerdict> {
    evaluate_fragment_on_cluster_with_config(
        cluster,
        frag,
        constructor,
        bg_policy,
        insert_qual,
        &Stage8EngineConfig::default(),
    )
}

/// Stage 8 unified fragment evaluator: executes the 100% untouched `8R.2` code path when
/// `cfg.is_baseline_8r2()` is `true`, and cleanly toggles `8D.1`, `8D.2`, `8E.1`, and `8D.3`
/// while preserving every `ln(100)` target-vs-decoy and counterfactual competition guard.
pub fn evaluate_fragment_on_cluster_with_config(
    cluster: &CliClusterSpec,
    frag: &CliFragmentEvalInput,
    constructor: CliIndelConstructor,
    bg_policy: CliBackgroundPolicy,
    insert_qual: u8,
    cfg: &Stage8EngineConfig,
) -> Vec<FocalTargetVerdict> {
    if frag.r2_seq.is_empty() {
        return evaluate_single_end_fragment_on_cluster(
            cluster,
            frag,
            constructor,
            bg_policy,
            insert_qual,
        );
    }
    let use_s8_scorer =
        cfg.enable_8d1_sym_frag || cfg.enable_8d2_forward_quot || cfg.enable_8d3_repeat_hmm;

    if frag.mapper_search_incomplete {
        return cluster
            .focal_targets
            .iter()
            .map(|(_, lid)| FocalTargetVerdict {
                locus_id: lid.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "mapper_search_incomplete",
                log_odds_alt_vs_ref: 0.0,
                min_competitor_margin_nats: f64::NEG_INFINITY,
                best_ref_score: f64::NEG_INFINITY,
                best_alt_score: f64::NEG_INFINITY,
                best_obs_decoy_score: f64::NEG_INFINITY,
                best_cf_decoy_score: f64::NEG_INFINITY,
                distinct_queries: 0,
                active_dag_paths: 0,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: 0.0,
            })
            .collect();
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

    let mut obs_score_cache: FxHashMap<Vec<u8>, f64> = FxHashMap::default();
    let mut obs_9c2_cache: FxHashMap<(Vec<u8>, usize, usize), f64> = FxHashMap::default();
    let mut mate_slice_cache = FragmentMateSliceCache::new();
    let mut obs_s8_cache: FxHashMap<
        (Vec<u8>, Vec<u8>),
        (Stage8TargetEval, Stage8TargetEval, Option<(usize, usize)>),
    > = FxHashMap::default();
    let mut verdicts = Vec::with_capacity(cluster.focal_targets.len());

    for &(focal_idx, ref locus_id) in &cluster.focal_targets {
        let focal_site = &cluster.sites[focal_idx];
        let (sub_start0, sub_end0) =
            active_bounds_for_focal(cluster, focal_idx, approx_lo_h, approx_hi_h);
        let (_, bg_pairs): (usize, Vec<CompressedBackgroundPair>) =
            build_active_dag_compressed_pairs(
                &cluster.full_reference,
                cluster.window_start0,
                sub_start0,
                sub_end0,
                &cluster.sites,
                focal_idx,
                iupac_union_byte,
            );
        let active_dag_paths = 2 * bg_pairs.len();

        // 8D.3b high-slip contraction-stutter abstention guard:
        if cfg.enable_8d3_repeat_hmm && !bg_pairs.is_empty() {
            let p0 = &bg_pairs[0];
            let env0 = compute_general_envelope(&p0.seq_slot0, &p0.seq_slot1);
            if let Some(tr0) = detect_focal_repeat_tract(
                &p0.seq_slot0,
                &p0.seq_slot1,
                env0.env_start,
                env0.env_end_ref,
                env0.env_end_alt,
            ) {
                if should_abstain_high_slip_stutter(
                    tr0,
                    env0.env_start,
                    env0.env_end_ref,
                    env0.env_end_alt,
                    &cfg.repeat_params,
                ) {
                    verdicts.push(FocalTargetVerdict {
                        locus_id: locus_id.clone(),
                        accepted_1b: false,
                        accepted_1a: false,
                        call: "UNRESOLVED",
                        reason: "high_slip_repeat_stutter_abstention",
                        log_odds_alt_vs_ref: 0.0,
                        min_competitor_margin_nats: 0.0,
                        best_ref_score: f64::NEG_INFINITY,
                        best_alt_score: f64::NEG_INFINITY,
                        best_obs_decoy_score: f64::NEG_INFINITY,
                        best_cf_decoy_score: f64::NEG_INFINITY,
                        distinct_queries: 0,
                        active_dag_paths,
                        haplotype_inferred_accepted: false,
                        haplotype_inferred_call: "UNRESOLVED",
                        haplotype_inferred_log_odds: 0.0,
                    });
                    continue;
                }
            }
        }

        let mut pair_scores: Vec<(f64, f64)> = Vec::with_capacity(bg_pairs.len());
        let mut pair_s8_meta: Vec<(Stage8TargetEval, Stage8TargetEval, Option<(usize, usize)>)> =
            Vec::with_capacity(if use_s8_scorer { bg_pairs.len() } else { 0 });
        let mut max_obs_target = f64::NEG_INFINITY;

        if use_s8_scorer {
            for p in &bg_pairs {
                let ck = (p.seq_slot0.clone(), p.seq_slot1.clone());
                let (ev0, ev1, rep_opt) = if let Some(&cached) = obs_s8_cache.get(&ck) {
                    cached
                } else {
                    let env_p = compute_general_envelope(&p.seq_slot0, &p.seq_slot1);
                    let e0 = score_target_haplotype_stage8(
                        q_fwd,
                        qual_fwd,
                        q_rev,
                        qual_rev,
                        &p.seq_slot0,
                        &p.seq_slot1,
                        env_p.env_start,
                        env_p.env_end_ref,
                        env_p.env_end_alt,
                        cfg,
                    );
                    let e1 = score_target_haplotype_stage8(
                        q_fwd,
                        qual_fwd,
                        q_rev,
                        qual_rev,
                        &p.seq_slot1,
                        &p.seq_slot0,
                        env_p.env_start,
                        env_p.env_end_alt,
                        env_p.env_end_ref,
                        cfg,
                    );
                    let r_opt = if cfg.enable_8d3_repeat_hmm {
                        detect_focal_repeat_tract(
                            &p.seq_slot0,
                            &p.seq_slot1,
                            env_p.env_start,
                            env_p.env_end_ref,
                            env_p.env_end_alt,
                        )
                        .map(|t| (t.period, t.shared_l_eff))
                    } else {
                        None
                    };
                    obs_s8_cache.insert(ck, (e0, e1, r_opt));
                    (e0, e1, r_opt)
                };
                max_obs_target = max_obs_target.max(ev0.score).max(ev1.score);
                pair_scores.push((ev0.score, ev1.score));
                pair_s8_meta.push((ev0, ev1, rep_opt));
            }
        } else if cfg.enable_9c2_focal_distal_partition {
            for p in &bg_pairs {
                let env_p = compute_general_envelope(&p.seq_slot0, &p.seq_slot1);
                let k0 = (p.seq_slot0.clone(), env_p.env_start, env_p.env_end_ref);
                let s0 = if let Some(&cached) = obs_9c2_cache.get(&k0) {
                    cached
                } else {
                    let v = score_focal_window_9c2_cached(
                        q_fwd,
                        qual_fwd,
                        q_rev,
                        qual_rev,
                        &p.seq_slot0,
                        env_p.env_start,
                        env_p.env_end_ref,
                        &mut mate_slice_cache,
                    );
                    obs_9c2_cache.insert(k0, v);
                    v
                };
                let k1 = (p.seq_slot1.clone(), env_p.env_start, env_p.env_end_alt);
                let s1 = if let Some(&cached) = obs_9c2_cache.get(&k1) {
                    cached
                } else {
                    let v = score_focal_window_9c2_cached(
                        q_fwd,
                        qual_fwd,
                        q_rev,
                        qual_rev,
                        &p.seq_slot1,
                        env_p.env_start,
                        env_p.env_end_alt,
                        &mut mate_slice_cache,
                    );
                    obs_9c2_cache.insert(k1, v);
                    v
                };
                max_obs_target = max_obs_target.max(s0).max(s1);
                pair_scores.push((s0, s1));
            }
        } else {
            for p in &bg_pairs {
                let s0 = if let Some(&cached) = obs_score_cache.get(p.seq_slot0.as_slice()) {
                    cached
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
                let s1 = if let Some(&cached) = obs_score_cache.get(p.seq_slot1.as_slice()) {
                    cached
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
                max_obs_target = max_obs_target.max(s0).max(s1);
                pair_scores.push((s0, s1));
            }
        }

        if !max_obs_target.is_finite() {
            verdicts.push(FocalTargetVerdict {
                locus_id: locus_id.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "unplaceable_on_donor_paths",
                log_odds_alt_vs_ref: 0.0,
                min_competitor_margin_nats: f64::NEG_INFINITY,
                best_ref_score: f64::NEG_INFINITY,
                best_alt_score: f64::NEG_INFINITY,
                best_obs_decoy_score: f64::NEG_INFINITY,
                best_cf_decoy_score: f64::NEG_INFINITY,
                distinct_queries: 0,
                active_dag_paths,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: 0.0,
            });
            continue;
        }

        // Aggregate focal slot `0` vs slot `1` evidence according to `bg_policy`:
        let (call_slot_opt, log_odds_s1_vs_s0, best_idx): (Option<u8>, f64, usize) = match bg_policy
        {
            CliBackgroundPolicy::Marginalized => {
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
                let lo = l1 - l0;
                let win_slot = if lo >= LN_100 {
                    Some(1_u8)
                } else if lo <= -LN_100 {
                    Some(0_u8)
                } else {
                    None
                };
                let b_idx = pair_scores
                    .iter()
                    .enumerate()
                    .max_by(|(_, a), (_, b)| a.0.max(a.1).total_cmp(&b.0.max(b.1)))
                    .map(|(i, _)| i)
                    .unwrap_or(0);
                (win_slot, lo, b_idx)
            }
            CliBackgroundPolicy::Maximized => {
                let mut l0 = f64::NEG_INFINITY;
                let mut l1 = f64::NEG_INFINITY;
                let mut b_idx = 0;
                let mut b_max = f64::NEG_INFINITY;
                for (i, &(s0, s1)) in pair_scores.iter().enumerate() {
                    l0 = l0.max(s0);
                    l1 = l1.max(s1);
                    let m = s0.max(s1);
                    if m > b_max {
                        b_max = m;
                        b_idx = i;
                    }
                }
                let lo = l1 - l0;
                let win_slot = if lo >= LN_100 {
                    Some(1_u8)
                } else if lo <= -LN_100 {
                    Some(0_u8)
                } else {
                    None
                };
                (win_slot, lo, b_idx)
            }
            CliBackgroundPolicy::RobustAgreement => {
                let mut agree_slot: Option<u8> = None;
                let mut min_abs_lo = f64::INFINITY;
                let mut signed_lo = 0.0;
                let mut disagreed = false;
                let mut b_idx = 0;
                let mut b_max = f64::NEG_INFINITY;
                for (i, &(s0, s1)) in pair_scores.iter().enumerate() {
                    let m = s0.max(s1);
                    if m > b_max {
                        b_max = m;
                        b_idx = i;
                    }
                    let lo_i = s1 - s0;
                    if m < max_obs_target - LN_100 && pair_scores.len() > 1 {
                        continue;
                    }
                    let slot_i = if lo_i >= LN_100 {
                        Some(1_u8)
                    } else if lo_i <= -LN_100 {
                        Some(0_u8)
                    } else {
                        None
                    };
                    match (agree_slot, slot_i) {
                        (_, None) => {
                            disagreed = true;
                            break;
                        }
                        (None, Some(sl)) => {
                            agree_slot = Some(sl);
                            min_abs_lo = lo_i.abs();
                            signed_lo = lo_i;
                        }
                        (Some(prev), Some(sl)) if prev == sl => {
                            if lo_i.abs() < min_abs_lo {
                                min_abs_lo = lo_i.abs();
                                signed_lo = lo_i;
                            }
                        }
                        _ => {
                            disagreed = true;
                            break;
                        }
                    }
                }
                if disagreed {
                    (None, 0.0, b_idx)
                } else {
                    (agree_slot, signed_lo, b_idx)
                }
            }
        };

        // Optional `8E.1` hierarchical phase-weighted channel (`--emit-haplotype-inferred`, `<= ln 49`):
        let (hi_slot_opt, hi_lo_s1_vs_s0) = if cfg.enable_8e1_haplotype_inferred {
            compute_haplotype_inferred_log_odds_8e1(
                &cluster.sites,
                focal_idx,
                &bg_pairs,
                &pair_scores,
                cfg.phase_flip_floor,
            )
        } else {
            (None, 0.0)
        };

        let slot0_is_ref = focal_site.donor_gt[0] == 0;
        let log_odds_alt_vs_ref = if slot0_is_ref {
            log_odds_s1_vs_s0
        } else {
            -log_odds_s1_vs_s0
        };
        let hi_log_odds_alt_vs_ref = if slot0_is_ref {
            hi_lo_s1_vs_s0
        } else {
            -hi_lo_s1_vs_s0
        };
        let (best_ref_score, best_alt_score) = if slot0_is_ref {
            (pair_scores[best_idx].0, pair_scores[best_idx].1)
        } else {
            (pair_scores[best_idx].1, pair_scores[best_idx].0)
        };

        let eval_slot_opt = call_slot_opt.or(hi_slot_opt);

        // Build required background sets (`8R.2a` + `9C.1a` pre-decoy `min_req_obs_score`):
        let indices_and_min_req_opt: Option<(Vec<usize>, f64)> = eval_slot_opt.map(|win_slot| {
            let idxs: Vec<usize> = match bg_policy {
                CliBackgroundPolicy::Marginalized => {
                    let win_max_sc = pair_scores
                        .iter()
                        .map(|&(s0, s1)| if win_slot == 0 { s0 } else { s1 })
                        .fold(f64::NEG_INFINITY, f64::max);
                    let mut cred_ranked: Vec<(usize, f64)> = pair_scores
                        .iter()
                        .enumerate()
                        .map(|(i, &(s0, s1))| (i, if win_slot == 0 { s0 } else { s1 }))
                        .filter(|&(_, sc)| sc.is_finite() && sc >= win_max_sc - LN_1000)
                        .collect();
                    cred_ranked.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
                    cred_ranked.truncate(MAX_CREDIBLE_BG_CHECK);
                    if cred_ranked.is_empty() {
                        vec![best_idx]
                    } else {
                        cred_ranked.into_iter().map(|(i, _)| i).collect()
                    }
                }
                CliBackgroundPolicy::Maximized => vec![best_idx],
                CliBackgroundPolicy::RobustAgreement => pair_scores
                    .iter()
                    .enumerate()
                    .filter(|&(_, &(s0, s1))| s0.max(s1) >= max_obs_target - LN_100)
                    .map(|(i, _)| i)
                    .collect(),
            };
            let min_req = idxs
                .iter()
                .map(|&i| {
                    if win_slot == 0 {
                        pair_scores[i].0
                    } else {
                        pair_scores[i].1
                    }
                })
                .fold(f64::INFINITY, f64::min);
            (idxs, min_req)
        });

        // Score observed fragment against off-target genomic decoy windows:
        let obs_cutoff = if cfg.enable_9c1a_obs_cutoff_fix {
            if let Some((_, min_req)) = indices_and_min_req_opt.as_ref() {
                if min_req.is_finite() {
                    *min_req - LN_100 - 1.0
                } else {
                    max_obs_target - LN_100 - 1.0
                }
            } else {
                max_obs_target - LN_100 - 1.0
            }
        } else {
            max_obs_target - LN_100 - 1.0
        };
        let obs_fwd_bound = PrecomputedMateBound::new(q_fwd, qual_fwd);
        let obs_rev_bound = PrecomputedMateBound::new(q_rev, qual_rev);
        let mut best_obs_decoy = f64::NEG_INFINITY;
        if use_s8_scorer {
            let slot_for_meta =
                eval_slot_opt.unwrap_or(if pair_scores[best_idx].1 >= pair_scores[best_idx].0 {
                    1
                } else {
                    0
                });
            let (ev0_b, ev1_b, rep_b) = pair_s8_meta[best_idx];
            let win_ev = if slot_for_meta == 0 { ev0_b } else { ev1_b };
            if frag.decoy_windows_are_unidirectional {
                for dec in &frag.decoy_windows {
                    let sd = score_decoy_bidir_stage8(
                        q_fwd,
                        qual_fwd,
                        q_rev,
                        qual_rev,
                        dec,
                        win_ev.best_w_shift,
                        win_ev.delta_focal,
                        rep_b,
                        obs_cutoff,
                        cfg,
                    );
                    if sd > best_obs_decoy {
                        best_obs_decoy = sd;
                    }
                }
            } else {
                for dec in &frag.decoy_windows {
                    let sd = score_decoy_unidir_stage8(
                        q_fwd,
                        qual_fwd,
                        q_rev,
                        qual_rev,
                        dec,
                        win_ev.best_w_shift,
                        win_ev.delta_focal,
                        rep_b,
                        obs_cutoff,
                        cfg,
                    );
                    if sd > best_obs_decoy {
                        best_obs_decoy = sd;
                    }
                }
            }
        } else if frag.decoy_windows_are_unidirectional {
            for dec in &frag.decoy_windows {
                let sd = PrecomputedMateBound::score_pair_pruned_bidir(
                    &obs_fwd_bound,
                    &obs_rev_bound,
                    dec,
                    obs_cutoff,
                );
                if sd > best_obs_decoy {
                    best_obs_decoy = sd;
                }
            }
        } else {
            for dec in &frag.decoy_windows {
                let (sd, _) = PrecomputedMateBound::score_pair_pruned_unidir(
                    &obs_fwd_bound,
                    &obs_rev_bound,
                    dec,
                    obs_cutoff,
                );
                if sd > best_obs_decoy {
                    best_obs_decoy = sd;
                }
            }
        }

        let (Some(win_slot), Some((indices_to_check, min_req_obs_score))) =
            (eval_slot_opt, indices_and_min_req_opt)
        else {
            verdicts.push(FocalTargetVerdict {
                locus_id: locus_id.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "insufficient_focal_allele_margin",
                log_odds_alt_vs_ref,
                min_competitor_margin_nats: 0.0,
                best_ref_score,
                best_alt_score,
                best_obs_decoy_score: best_obs_decoy,
                best_cf_decoy_score: f64::NEG_INFINITY,
                distinct_queries: 0,
                active_dag_paths,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: hi_log_odds_alt_vs_ref,
            });
            continue;
        };

        // Stage `9C.2`: Check ectopic in-window paralog competition (`P_distal`) on `+` and `-` strands
        // across the ENTIRE `[win_lo0, win_hi0)` donor cluster window before accepting `obs_dec_margin >= LN_100`:
        let (outer_prefix_9c2, outer_suffix_9c2) = if cfg.enable_9c2_focal_distal_partition {
            build_outer_flank_iupac_9c2(cluster, sub_start0, sub_end0)
        } else {
            (Vec::new(), Vec::new())
        };
        let off_9c2 = outer_prefix_9c2.len();
        if cfg.enable_9c2_focal_distal_partition && min_req_obs_score.is_finite() {
            let inwin_cut = min_req_obs_score - LN_100 - 1.0;
            for &idx_b in &indices_to_check {
                let p_b = &bg_pairs[idx_b];
                let (src_h, opp_h) = if win_slot == 0 {
                    (&p_b.seq_slot0[..], &p_b.seq_slot1[..])
                } else {
                    (&p_b.seq_slot1[..], &p_b.seq_slot0[..])
                };
                if let Some((_, t_f0, _, _, t_r1)) = best_fr_placement_cached(
                    q_fwd,
                    qual_fwd,
                    q_rev,
                    qual_rev,
                    src_h,
                    &mut mate_slice_cache,
                ) {
                    let env_b = compute_general_envelope(src_h, opp_h);
                    let full_src =
                        stitch_full_window_9c2(&outer_prefix_9c2, src_h, &outer_suffix_9c2);
                    let full_opp =
                        stitch_full_window_9c2(&outer_prefix_9c2, opp_h, &outer_suffix_9c2);
                    let ect_src = max_ectopic_in_window_score_9c2_cached(
                        &obs_fwd_bound,
                        &obs_rev_bound,
                        &full_src,
                        off_9c2 + env_b.env_start,
                        off_9c2 + env_b.env_end_ref,
                        off_9c2 + t_f0,
                        off_9c2 + t_r1,
                        off_9c2 + env_b.env_end_ref,
                        env_b.delta_abs,
                        inwin_cut,
                        &mut mate_slice_cache,
                    );
                    let ect_opp = max_ectopic_in_window_score_9c2_cached(
                        &obs_fwd_bound,
                        &obs_rev_bound,
                        &full_opp,
                        off_9c2 + env_b.env_start,
                        off_9c2 + env_b.env_end_alt,
                        off_9c2 + t_f0,
                        off_9c2 + t_r1,
                        off_9c2 + env_b.env_end_ref,
                        env_b.delta_abs,
                        inwin_cut,
                        &mut mate_slice_cache,
                    );
                    best_obs_decoy = best_obs_decoy.max(ect_src).max(ect_opp);
                }
            }
        }
        let obs_dec_margin = if !min_req_obs_score.is_finite() {
            f64::NEG_INFINITY
        } else if best_obs_decoy.is_finite() {
            min_req_obs_score - best_obs_decoy
        } else {
            f64::INFINITY
        };
        if obs_dec_margin < LN_100 {
            verdicts.push(FocalTargetVerdict {
                locus_id: locus_id.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "observed_decoy_competition",
                log_odds_alt_vs_ref,
                min_competitor_margin_nats: obs_dec_margin,
                best_ref_score,
                best_alt_score,
                best_obs_decoy_score: best_obs_decoy,
                best_cf_decoy_score: f64::NEG_INFINITY,
                distinct_queries: 0,
                active_dag_paths,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: hi_log_odds_alt_vs_ref,
            });
            continue;
        }

        let mut distinct_queries = 0_usize;
        let mut cf_cache: FxHashMap<
            (Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>),
            (f64, f64, bool),
        > = FxHashMap::with_capacity_and_hasher(indices_to_check.len(), Default::default());
        let mut min_cf_margin = obs_dec_margin;
        let mut max_cf_decoy_score = f64::NEG_INFINITY;
        let mut all_cf_ok = true;
        let mut all_1a_ok = true;

        for idx_b in indices_to_check {
            let p = &bg_pairs[idx_b];
            let (src_hap, opp_hap) = if win_slot == 0 {
                (&p.seq_slot0[..], &p.seq_slot1[..])
            } else {
                (&p.seq_slot1[..], &p.seq_slot0[..])
            };

            match constructor {
                CliIndelConstructor::Twin5p => {
                    let Some(((cf_f, cf_fq, cf_r, cf_rq), geom_1a)) = construct_2a_twin5p_with_cfg(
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
                        all_cf_ok = false;
                        break;
                    };
                    let key = (
                        cf_f.clone(),
                        cf_fq.clone(),
                        cf_r.clone(),
                        cf_rq.clone(),
                        if cfg.enable_9c2_focal_distal_partition {
                            let mut k = opp_hap.to_vec();
                            k.push(b'|');
                            k.extend_from_slice(src_hap);
                            k
                        } else {
                            opp_hap.to_vec()
                        },
                    );
                    let (m_cf, cf_dec_sc, g1a) = if let Some(&cached) = cf_cache.get(&key) {
                        cached
                    } else {
                        distinct_queries += 1;
                        let mut cf_slice_cache = FragmentMateSliceCache::new();
                        let (opp_sc, cf_w_sh, cf_del_f, cf_rep_opt) = if use_s8_scorer {
                            let env_cf = compute_general_envelope(opp_hap, src_hap);
                            let opp_ev = score_target_haplotype_stage8(
                                &cf_f,
                                &cf_fq,
                                &cf_r,
                                &cf_rq,
                                opp_hap,
                                src_hap,
                                env_cf.env_start,
                                env_cf.env_end_ref,
                                env_cf.env_end_alt,
                                cfg,
                            );
                            (
                                opp_ev.score,
                                opp_ev.best_w_shift,
                                opp_ev.delta_focal,
                                pair_s8_meta[idx_b].2,
                            )
                        } else if cfg.enable_9c2_focal_distal_partition {
                            let env_cf = compute_general_envelope(opp_hap, src_hap);
                            let sc_v = score_focal_window_9c2_cached(
                                &cf_f,
                                &cf_fq,
                                &cf_r,
                                &cf_rq,
                                opp_hap,
                                env_cf.env_start,
                                env_cf.env_end_ref,
                                &mut cf_slice_cache,
                            );
                            (sc_v, 0, 0, None)
                        } else {
                            let (sc_v, _) = free_end_viterbi_fr_pair_score_pruned(
                                &cf_f,
                                &cf_fq,
                                &cf_r,
                                &cf_rq,
                                opp_hap,
                                f64::NEG_INFINITY,
                            );
                            (sc_v, 0, 0, None)
                        };
                        if !opp_sc.is_finite() {
                            cf_cache.insert(key, (f64::NEG_INFINITY, f64::NEG_INFINITY, false));
                            all_cf_ok = false;
                            break;
                        }
                        let cut = opp_sc - LN_100 - 1.0;
                        let cf_fwd_b = PrecomputedMateBound::new(&cf_f, &cf_fq);
                        let cf_rev_b = PrecomputedMateBound::new(&cf_r, &cf_rq);
                        let mut cf_dec = f64::NEG_INFINITY;
                        if use_s8_scorer {
                            if frag.decoy_windows_are_unidirectional {
                                for dec in &frag.decoy_windows {
                                    let sd = score_decoy_bidir_stage8(
                                        &cf_f, &cf_fq, &cf_r, &cf_rq, dec, cf_w_sh, cf_del_f,
                                        cf_rep_opt, cut, cfg,
                                    );
                                    if sd > cf_dec {
                                        cf_dec = sd;
                                    }
                                }
                            } else {
                                for dec in &frag.decoy_windows {
                                    let sd = score_decoy_unidir_stage8(
                                        &cf_f, &cf_fq, &cf_r, &cf_rq, dec, cf_w_sh, cf_del_f,
                                        cf_rep_opt, cut, cfg,
                                    );
                                    if sd > cf_dec {
                                        cf_dec = sd;
                                    }
                                }
                            }
                        } else if frag.decoy_windows_are_unidirectional {
                            for dec in &frag.decoy_windows {
                                let sd = PrecomputedMateBound::score_pair_pruned_bidir(
                                    &cf_fwd_b, &cf_rev_b, dec, cut,
                                );
                                if sd > cf_dec {
                                    cf_dec = sd;
                                }
                            }
                        } else {
                            for dec in &frag.decoy_windows {
                                let (sd, _) = PrecomputedMateBound::score_pair_pruned_unidir(
                                    &cf_fwd_b, &cf_rev_b, dec, cut,
                                );
                                if sd > cf_dec {
                                    cf_dec = sd;
                                }
                            }
                        }
                        if cfg.enable_9c2_focal_distal_partition {
                            if let Some((_, t_f0, _, _, t_r1)) = best_fr_placement_cached(
                                &cf_f,
                                &cf_fq,
                                &cf_r,
                                &cf_rq,
                                opp_hap,
                                &mut cf_slice_cache,
                            ) {
                                let env_cf = compute_general_envelope(opp_hap, src_hap);
                                let full_opp = stitch_full_window_9c2(
                                    &outer_prefix_9c2,
                                    opp_hap,
                                    &outer_suffix_9c2,
                                );
                                let full_src = stitch_full_window_9c2(
                                    &outer_prefix_9c2,
                                    src_hap,
                                    &outer_suffix_9c2,
                                );
                                let ect_opp = max_ectopic_in_window_score_9c2_cached(
                                    &cf_fwd_b,
                                    &cf_rev_b,
                                    &full_opp,
                                    off_9c2 + env_cf.env_start,
                                    off_9c2 + env_cf.env_end_ref,
                                    off_9c2 + t_f0,
                                    off_9c2 + t_r1,
                                    off_9c2 + env_cf.env_end_ref,
                                    env_cf.delta_abs,
                                    cut,
                                    &mut cf_slice_cache,
                                );
                                let ect_src = max_ectopic_in_window_score_9c2_cached(
                                    &cf_fwd_b,
                                    &cf_rev_b,
                                    &full_src,
                                    off_9c2 + env_cf.env_start,
                                    off_9c2 + env_cf.env_end_alt,
                                    off_9c2 + t_f0,
                                    off_9c2 + t_r1,
                                    off_9c2 + env_cf.env_end_ref,
                                    env_cf.delta_abs,
                                    cut,
                                    &mut cf_slice_cache,
                                );
                                cf_dec = cf_dec.max(ect_opp).max(ect_src);
                            }
                        }
                        let m = if cf_dec.is_finite() {
                            opp_sc - cf_dec
                        } else {
                            f64::INFINITY
                        };
                        cf_cache.insert(key, (m, cf_dec, geom_1a));
                        (m, cf_dec, geom_1a)
                    };
                    max_cf_decoy_score = max_cf_decoy_score.max(cf_dec_sc);
                    if m_cf < LN_100 {
                        all_cf_ok = false;
                        min_cf_margin = min_cf_margin.min(m_cf);
                        break;
                    }
                    min_cf_margin = min_cf_margin.min(m_cf);
                    all_1a_ok = all_1a_ok && g1a;
                }
                CliIndelConstructor::SharedFootprint => {
                    let Some(((red_f, red_fq, red_r, red_rq), (cf_f, cf_fq, cf_r, cf_rq), geom_1a)) =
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
                        all_cf_ok = false;
                        break;
                    };
                    let env_sf = compute_general_envelope(src_hap, opp_hap);
                    let mut red_slice_cache = FragmentMateSliceCache::new();
                    let (red_src_sc, red_opp_sc, red_w_sh, red_del_f) = if use_s8_scorer {
                        let r_src = score_target_haplotype_stage8(
                            &red_f,
                            &red_fq,
                            &red_r,
                            &red_rq,
                            src_hap,
                            opp_hap,
                            env_sf.env_start,
                            env_sf.env_end_ref,
                            env_sf.env_end_alt,
                            cfg,
                        );
                        let r_opp = score_target_haplotype_stage8(
                            &red_f,
                            &red_fq,
                            &red_r,
                            &red_rq,
                            opp_hap,
                            src_hap,
                            env_sf.env_start,
                            env_sf.env_end_alt,
                            env_sf.env_end_ref,
                            cfg,
                        );
                        (
                            r_src.score,
                            r_opp.score,
                            r_src.best_w_shift,
                            r_src.delta_focal,
                        )
                    } else if cfg.enable_9c2_focal_distal_partition {
                        let rs = score_focal_window_9c2_cached(
                            &red_f,
                            &red_fq,
                            &red_r,
                            &red_rq,
                            src_hap,
                            env_sf.env_start,
                            env_sf.env_end_ref,
                            &mut red_slice_cache,
                        );
                        let ro = score_focal_window_9c2_cached(
                            &red_f,
                            &red_fq,
                            &red_r,
                            &red_rq,
                            opp_hap,
                            env_sf.env_start,
                            env_sf.env_end_alt,
                            &mut red_slice_cache,
                        );
                        (rs, ro, 0, 0)
                    } else {
                        let (rs, _) = free_end_viterbi_fr_pair_score_pruned(
                            &red_f,
                            &red_fq,
                            &red_r,
                            &red_rq,
                            src_hap,
                            f64::NEG_INFINITY,
                        );
                        let (ro, _) = free_end_viterbi_fr_pair_score_pruned(
                            &red_f,
                            &red_fq,
                            &red_r,
                            &red_rq,
                            opp_hap,
                            f64::NEG_INFINITY,
                        );
                        (rs, ro, 0, 0)
                    };
                    if !red_src_sc.is_finite() || (red_src_sc - red_opp_sc) < LN_100 {
                        all_cf_ok = false;
                        break;
                    }
                    let key = (
                        cf_f.clone(),
                        cf_fq.clone(),
                        cf_r.clone(),
                        cf_rq.clone(),
                        if cfg.enable_9c2_focal_distal_partition {
                            let mut k = opp_hap.to_vec();
                            k.push(b'|');
                            k.extend_from_slice(src_hap);
                            k.push(b'|');
                            k.extend_from_slice(&red_f);
                            k.push(b'|');
                            k.extend_from_slice(&red_r);
                            k
                        } else {
                            opp_hap.to_vec()
                        },
                    );
                    let (m_cf, cf_dec_sc, g1a) = if let Some(&cached) = cf_cache.get(&key) {
                        cached
                    } else {
                        distinct_queries += 1;
                        let mut cf_slice_cache = FragmentMateSliceCache::new();
                        let (opp_sc, cf_w_sh, cf_del_f, cf_rep_opt) = if use_s8_scorer {
                            let opp_ev = score_target_haplotype_stage8(
                                &cf_f,
                                &cf_fq,
                                &cf_r,
                                &cf_rq,
                                opp_hap,
                                src_hap,
                                env_sf.env_start,
                                env_sf.env_end_alt,
                                env_sf.env_end_ref,
                                cfg,
                            );
                            (
                                opp_ev.score,
                                opp_ev.best_w_shift,
                                opp_ev.delta_focal,
                                pair_s8_meta[idx_b].2,
                            )
                        } else if cfg.enable_9c2_focal_distal_partition {
                            let sc_v = score_focal_window_9c2_cached(
                                &cf_f,
                                &cf_fq,
                                &cf_r,
                                &cf_rq,
                                opp_hap,
                                env_sf.env_start,
                                env_sf.env_end_alt,
                                &mut cf_slice_cache,
                            );
                            (sc_v, 0, 0, None)
                        } else {
                            let (sc_v, _) = free_end_viterbi_fr_pair_score_pruned(
                                &cf_f,
                                &cf_fq,
                                &cf_r,
                                &cf_rq,
                                opp_hap,
                                f64::NEG_INFINITY,
                            );
                            (sc_v, 0, 0, None)
                        };
                        if !opp_sc.is_finite() {
                            cf_cache.insert(key, (f64::NEG_INFINITY, f64::NEG_INFINITY, false));
                            all_cf_ok = false;
                            break;
                        }
                        let cut_cf = opp_sc - LN_100 - 1.0;
                        let cut_red = red_src_sc - LN_100 - 1.0;
                        let cf_fwd_b = PrecomputedMateBound::new(&cf_f, &cf_fq);
                        let cf_rev_b = PrecomputedMateBound::new(&cf_r, &cf_rq);
                        let red_fwd_b = PrecomputedMateBound::new(&red_f, &red_fq);
                        let red_rev_b = PrecomputedMateBound::new(&red_r, &red_rq);
                        let mut best_dec_m = f64::INFINITY;
                        let mut worst_dec_sc = f64::NEG_INFINITY;
                        if use_s8_scorer {
                            if frag.decoy_windows_are_unidirectional {
                                for dec in &frag.decoy_windows {
                                    let sd_cf = score_decoy_bidir_stage8(
                                        &cf_f, &cf_fq, &cf_r, &cf_rq, dec, cf_w_sh, cf_del_f,
                                        cf_rep_opt, cut_cf, cfg,
                                    );
                                    if sd_cf.is_finite() {
                                        best_dec_m = best_dec_m.min(opp_sc - sd_cf);
                                        worst_dec_sc = worst_dec_sc.max(sd_cf);
                                    }
                                    let sd_red = score_decoy_bidir_stage8(
                                        &red_f, &red_fq, &red_r, &red_rq, dec, red_w_sh, red_del_f,
                                        cf_rep_opt, cut_red, cfg,
                                    );
                                    if sd_red.is_finite() {
                                        best_dec_m = best_dec_m.min(red_src_sc - sd_red);
                                        worst_dec_sc = worst_dec_sc.max(sd_red);
                                    }
                                }
                            } else {
                                for dec in &frag.decoy_windows {
                                    let sd_cf = score_decoy_unidir_stage8(
                                        &cf_f, &cf_fq, &cf_r, &cf_rq, dec, cf_w_sh, cf_del_f,
                                        cf_rep_opt, cut_cf, cfg,
                                    );
                                    if sd_cf.is_finite() {
                                        best_dec_m = best_dec_m.min(opp_sc - sd_cf);
                                        worst_dec_sc = worst_dec_sc.max(sd_cf);
                                    }
                                    let sd_red = score_decoy_unidir_stage8(
                                        &red_f, &red_fq, &red_r, &red_rq, dec, red_w_sh, red_del_f,
                                        cf_rep_opt, cut_red, cfg,
                                    );
                                    if sd_red.is_finite() {
                                        best_dec_m = best_dec_m.min(red_src_sc - sd_red);
                                        worst_dec_sc = worst_dec_sc.max(sd_red);
                                    }
                                }
                            }
                        } else if frag.decoy_windows_are_unidirectional {
                            for dec in &frag.decoy_windows {
                                let sd_cf = PrecomputedMateBound::score_pair_pruned_bidir(
                                    &cf_fwd_b, &cf_rev_b, dec, cut_cf,
                                );
                                if sd_cf.is_finite() {
                                    best_dec_m = best_dec_m.min(opp_sc - sd_cf);
                                    worst_dec_sc = worst_dec_sc.max(sd_cf);
                                }
                                let sd_red = PrecomputedMateBound::score_pair_pruned_bidir(
                                    &red_fwd_b, &red_rev_b, dec, cut_red,
                                );
                                if sd_red.is_finite() {
                                    best_dec_m = best_dec_m.min(red_src_sc - sd_red);
                                    worst_dec_sc = worst_dec_sc.max(sd_red);
                                }
                            }
                        } else {
                            for dec in &frag.decoy_windows {
                                let (sd_cf, _) = PrecomputedMateBound::score_pair_pruned_unidir(
                                    &cf_fwd_b, &cf_rev_b, dec, cut_cf,
                                );
                                if sd_cf.is_finite() {
                                    best_dec_m = best_dec_m.min(opp_sc - sd_cf);
                                    worst_dec_sc = worst_dec_sc.max(sd_cf);
                                }
                                let (sd_red, _) = PrecomputedMateBound::score_pair_pruned_unidir(
                                    &red_fwd_b, &red_rev_b, dec, cut_red,
                                );
                                if sd_red.is_finite() {
                                    best_dec_m = best_dec_m.min(red_src_sc - sd_red);
                                    worst_dec_sc = worst_dec_sc.max(sd_red);
                                }
                            }
                        }
                        if cfg.enable_9c2_focal_distal_partition {
                            let full_opp = stitch_full_window_9c2(
                                &outer_prefix_9c2,
                                opp_hap,
                                &outer_suffix_9c2,
                            );
                            let full_src = stitch_full_window_9c2(
                                &outer_prefix_9c2,
                                src_hap,
                                &outer_suffix_9c2,
                            );
                            if let Some((_, t_f0, _, _, t_r1)) = best_fr_placement_cached(
                                &cf_f,
                                &cf_fq,
                                &cf_r,
                                &cf_rq,
                                opp_hap,
                                &mut cf_slice_cache,
                            ) {
                                let ect_opp = max_ectopic_in_window_score_9c2_cached(
                                    &cf_fwd_b,
                                    &cf_rev_b,
                                    &full_opp,
                                    off_9c2 + env_sf.env_start,
                                    off_9c2 + env_sf.env_end_alt,
                                    off_9c2 + t_f0,
                                    off_9c2 + t_r1,
                                    off_9c2 + env_sf.env_end_alt,
                                    env_sf.delta_abs,
                                    cut_cf,
                                    &mut cf_slice_cache,
                                );
                                let ect_src = max_ectopic_in_window_score_9c2_cached(
                                    &cf_fwd_b,
                                    &cf_rev_b,
                                    &full_src,
                                    off_9c2 + env_sf.env_start,
                                    off_9c2 + env_sf.env_end_ref,
                                    off_9c2 + t_f0,
                                    off_9c2 + t_r1,
                                    off_9c2 + env_sf.env_end_alt,
                                    env_sf.delta_abs,
                                    cut_cf,
                                    &mut cf_slice_cache,
                                );
                                let sd_cf_ect = ect_opp.max(ect_src);
                                if sd_cf_ect.is_finite() {
                                    best_dec_m = best_dec_m.min(opp_sc - sd_cf_ect);
                                    worst_dec_sc = worst_dec_sc.max(sd_cf_ect);
                                }
                            }
                            if let Some((_, r_f0, _, _, r_r1)) = best_fr_placement_cached(
                                &red_f,
                                &red_fq,
                                &red_r,
                                &red_rq,
                                src_hap,
                                &mut red_slice_cache,
                            ) {
                                let ect_src = max_ectopic_in_window_score_9c2_cached(
                                    &red_fwd_b,
                                    &red_rev_b,
                                    &full_src,
                                    off_9c2 + env_sf.env_start,
                                    off_9c2 + env_sf.env_end_ref,
                                    off_9c2 + r_f0,
                                    off_9c2 + r_r1,
                                    off_9c2 + env_sf.env_end_ref,
                                    env_sf.delta_abs,
                                    cut_red,
                                    &mut red_slice_cache,
                                );
                                let ect_opp = max_ectopic_in_window_score_9c2_cached(
                                    &red_fwd_b,
                                    &red_rev_b,
                                    &full_opp,
                                    off_9c2 + env_sf.env_start,
                                    off_9c2 + env_sf.env_end_alt,
                                    off_9c2 + r_f0,
                                    off_9c2 + r_r1,
                                    off_9c2 + env_sf.env_end_ref,
                                    env_sf.delta_abs,
                                    cut_red,
                                    &mut red_slice_cache,
                                );
                                let sd_red_ect = ect_src.max(ect_opp);
                                if sd_red_ect.is_finite() {
                                    best_dec_m = best_dec_m.min(red_src_sc - sd_red_ect);
                                    worst_dec_sc = worst_dec_sc.max(sd_red_ect);
                                }
                            }
                        }
                        cf_cache.insert(key, (best_dec_m, worst_dec_sc, geom_1a));
                        (best_dec_m, worst_dec_sc, geom_1a)
                    };
                    max_cf_decoy_score = max_cf_decoy_score.max(cf_dec_sc);
                    if m_cf < LN_100 {
                        all_cf_ok = false;
                        min_cf_margin = min_cf_margin.min(m_cf);
                        break;
                    }
                    min_cf_margin = min_cf_margin.min(m_cf);
                    all_1a_ok = all_1a_ok && g1a;
                }
            }
        }

        if !all_cf_ok {
            verdicts.push(FocalTargetVerdict {
                locus_id: locus_id.clone(),
                accepted_1b: false,
                accepted_1a: false,
                call: "UNRESOLVED",
                reason: "counterfactual_decoy_or_reduced_footprint_rejected",
                log_odds_alt_vs_ref,
                min_competitor_margin_nats: min_cf_margin,
                best_ref_score,
                best_alt_score,
                best_obs_decoy_score: best_obs_decoy,
                best_cf_decoy_score: max_cf_decoy_score,
                distinct_queries,
                active_dag_paths,
                haplotype_inferred_accepted: false,
                haplotype_inferred_call: "UNRESOLVED",
                haplotype_inferred_log_odds: hi_log_odds_alt_vs_ref,
            });
            continue;
        }

        // Default direct channel (`eps_sw == 0.50` strictly preserved):
        let (accepted_1b, accepted_1a, call_str, reason_str) =
            if let Some(direct_slot) = call_slot_opt {
                let win_allele_idx = focal_site.donor_gt[direct_slot as usize];
                let c_s = if win_allele_idx == 0 { "REF" } else { "ALT" };
                (true, all_1a_ok, c_s, "accepted")
            } else {
                (
                    false,
                    false,
                    "UNRESOLVED",
                    "insufficient_focal_allele_margin",
                )
            };

        // Optional `--emit-haplotype-inferred` channel (`8E.1`, `<= ln 49` + mandatory direct tie-break + full decoy checks):
        let (hi_accepted, hi_call_str) = if cfg.enable_8e1_haplotype_inferred {
            if let Some(hi_slot) = hi_slot_opt.or(call_slot_opt) {
                let hi_allele_idx = focal_site.donor_gt[hi_slot as usize];
                (true, if hi_allele_idx == 0 { "REF" } else { "ALT" })
            } else {
                (false, "UNRESOLVED")
            }
        } else {
            (false, "UNRESOLVED")
        };

        assert!(
            !accepted_1a || accepted_1b,
            "AcceptedIds(1A) <= AcceptedIds(1B) invariant violated"
        );

        verdicts.push(FocalTargetVerdict {
            locus_id: locus_id.clone(),
            accepted_1b,
            accepted_1a,
            call: call_str,
            reason: reason_str,
            log_odds_alt_vs_ref,
            min_competitor_margin_nats: min_cf_margin,
            best_ref_score,
            best_alt_score,
            best_obs_decoy_score: best_obs_decoy,
            best_cf_decoy_score: max_cf_decoy_score,
            distinct_queries,
            active_dag_paths,
            haplotype_inferred_accepted: hi_accepted,
            haplotype_inferred_call: hi_call_str,
            haplotype_inferred_log_odds: hi_log_odds_alt_vs_ref,
        });
    }

    verdicts
}

pub(crate) fn parse_single_cluster_dict(d: &Bound<'_, PyDict>) -> PyResult<CliClusterSpec> {
    let cluster_id: String = d
        .get_item("cluster_id")?
        .ok_or_else(|| PyValueError::new_err("missing cluster_id"))?
        .extract()?;
    let chrom: String = d
        .get_item("chrom")?
        .ok_or_else(|| PyValueError::new_err("missing chrom"))?
        .extract()?;
    let window_start0: usize = d
        .get_item("window_start0")?
        .ok_or_else(|| PyValueError::new_err("missing window_start0"))?
        .extract()?;
    let ref_str: String = d
        .get_item("full_reference")?
        .ok_or_else(|| PyValueError::new_err("missing full_reference"))?
        .extract()?;

    let sites_py = d
        .get_item("sites")?
        .ok_or_else(|| PyValueError::new_err("missing sites"))?;
    let sites_list = sites_py.cast::<PyList>()?;

    let mut sites = Vec::with_capacity(sites_list.len());
    let mut focal_targets = Vec::new();
    for s_item in sites_list.iter() {
        let tup = s_item.cast::<pyo3::types::PyTuple>()?;
        let (pos0, alleles_s, gt0, gt1, ps_opt, is_focal, is_masked, lid): (
            usize,
            Vec<String>,
            u8,
            u8,
            Option<u32>,
            bool,
            bool,
            String,
        ) = if tup.len() == 8 {
            tup.extract()?
        } else {
            let (p0, al, g0, g1, ps, is_f, l): (
                usize,
                Vec<String>,
                u8,
                u8,
                Option<u32>,
                bool,
                String,
            ) = tup.extract()?;
            (p0, al, g0, g1, ps, is_f, false, l)
        };
        let idx = sites.len();
        sites.push(MultiVariantSite {
            pos0,
            alleles: alleles_s
                .into_iter()
                .map(|a| a.into_bytes().to_ascii_uppercase())
                .collect(),
            donor_gt: [gt0, gt1],
            phase_set: ps_opt,
            is_held_out_truth_marker: is_masked,
        });
        if is_focal && !is_masked {
            focal_targets.push((idx, lid));
        }
    }

    Ok(CliClusterSpec {
        cluster_id,
        chrom,
        window_start0,
        full_reference: ref_str.into_bytes().to_ascii_uppercase(),
        sites,
        focal_targets,
    })
}

fn parse_clusters_from_py(clusters: &Bound<'_, PyList>) -> PyResult<Vec<CliClusterSpec>> {
    let mut out = Vec::with_capacity(clusters.len());
    for item in clusters.iter() {
        let d = item.cast::<PyDict>()?;
        out.push(parse_single_cluster_dict(d)?);
    }
    Ok(out)
}

/// PyO3 batch query builder for `wasp2-map make-reads --variants {indel, joint}`.
#[pyfunction]
#[pyo3(signature = (clusters, fragments, constructor="twin5p", insert_qual=20, num_threads=4, engine_config=None))]
pub fn prepare_combinatorics_queries_batch_py(
    py: Python<'_>,
    clusters: &Bound<'_, PyList>,
    fragments: &Bound<'_, PyList>,
    constructor: &str,
    insert_qual: u8,
    num_threads: usize,
    engine_config: Option<&Bound<'_, PyDict>>,
) -> PyResult<Py<PyAny>> {
    let c_mode = CliIndelConstructor::parse(constructor).map_err(PyValueError::new_err)?;
    let stage8_cfg = Stage8EngineConfig::from_py_dict_opt(engine_config)?;
    let rust_clusters = parse_clusters_from_py(clusters)?;

    let mut rust_frags = Vec::with_capacity(fragments.len());
    for item in fragments.iter() {
        let d = item.cast::<PyDict>()?;
        let qname: String = d
            .get_item("qname")?
            .ok_or_else(|| PyValueError::new_err("missing qname"))?
            .extract()?;
        let cluster_index: usize = d
            .get_item("cluster_index")?
            .ok_or_else(|| PyValueError::new_err("missing cluster_index"))?
            .extract()?;
        if cluster_index >= rust_clusters.len() {
            return Err(PyValueError::new_err("cluster_index out of bounds"));
        }
        let r1_s: String = d
            .get_item("r1_seq")?
            .ok_or_else(|| PyValueError::new_err("missing r1_seq"))?
            .extract()?;
        let r1_q: Vec<u8> = d
            .get_item("r1_qual")?
            .ok_or_else(|| PyValueError::new_err("missing r1_qual"))?
            .extract()?;
        let r2_s: String = d
            .get_item("r2_seq")?
            .ok_or_else(|| PyValueError::new_err("missing r2_seq"))?
            .extract()?;
        let r2_q: Vec<u8> = d
            .get_item("r2_qual")?
            .ok_or_else(|| PyValueError::new_err("missing r2_qual"))?
            .extract()?;
        let cycle_len: usize = match d.get_item("cycle_len")? {
            Some(v) => v.extract()?,
            None => r1_s.len().max(r2_s.len()),
        };
        rust_frags.push(CliFragmentPrepInput {
            qname,
            cluster_index,
            r1_seq: r1_s.into_bytes().to_ascii_uppercase(),
            r1_qual: r1_q,
            r2_seq: r2_s.into_bytes().to_ascii_uppercase(),
            r2_qual: r2_q,
            cycle_len,
        });
    }

    let n_threads = num_threads.clamp(1, 16);
    let results: Vec<(String, Vec<EmittedFastqPair>)> = py
        .detach(|| -> Result<Vec<(String, Vec<EmittedFastqPair>)>, String> {
            let pool = shared_rayon_pool(n_threads)?;
            Ok(pool.install(|| {
                rust_frags
                    .par_iter()
                    .map(|f| {
                        let qs = prepare_fragment_queries_with_config(
                            &rust_clusters[f.cluster_index],
                            f,
                            c_mode,
                            insert_qual,
                            &stage8_cfg,
                        );
                        (f.qname.clone(), qs)
                    })
                    .collect()
            }))
        })
        .map_err(PyValueError::new_err)?;

    let out = PyList::empty(py);
    for (qn, qs) in results {
        let row = PyDict::new(py);
        row.set_item("qname", qn)?;
        let q_list = PyList::empty(py);
        for qp in qs {
            q_list.append((
                String::from_utf8_lossy(&qp.r1_seq).into_owned(),
                qp.r1_qual,
                String::from_utf8_lossy(&qp.r2_seq).into_owned(),
                qp.r2_qual,
            ))?;
        }
        row.set_item("queries", q_list)?;
        out.append(row)?;
    }
    Ok(out.unbind().into_any())
}

/// Pure-Rust off-target decoy interval padding, contig clamping, per-chromosome sorting/merging,
/// and `max_windows` saturation check (`0`-diff parity with `combinatorics_indels.py` lines 1543-1574).
#[pyfunction]
#[pyo3(signature = (raw_hits, contig_lengths, decoy_pad_bp=180, max_windows=64))]
pub fn merge_and_clamp_decoy_intervals_py(
    raw_hits: Vec<(String, i64, i64)>,
    contig_lengths: HashMap<String, usize>,
    decoy_pad_bp: usize,
    max_windows: usize,
) -> PyResult<(bool, Vec<(String, usize, usize)>)> {
    let mut by_ch: BTreeMap<String, Vec<(usize, usize)>> = BTreeMap::new();
    let pad_i64 = decoy_pad_bp as i64;
    for (ch, lo_raw, hi_raw) in raw_hits {
        if let Some(&c_len) = contig_lengths.get(&ch) {
            let lo = (lo_raw - pad_i64).max(0) as usize;
            let hi = ((hi_raw + pad_i64).max(0) as usize).min(c_len);
            by_ch.entry(ch).or_default().push((lo.min(c_len), hi));
        }
    }
    let mut merged_out: Vec<(String, usize, usize)> = Vec::new();
    let mut saturated = false;
    for (ch, mut ivs) in by_ch {
        ivs.sort_unstable();
        let mut merged: Vec<(usize, usize)> = Vec::with_capacity(ivs.len());
        for (lo, hi) in ivs {
            if let Some(last) = merged.last_mut() {
                if lo <= last.1 {
                    last.1 = last.1.max(hi);
                } else {
                    merged.push((lo, hi));
                }
            } else {
                merged.push((lo, hi));
            }
        }
        for (lo, hi) in merged {
            if merged_out.len() >= max_windows {
                saturated = true;
                break;
            }
            merged_out.push((ch.clone(), lo, hi));
        }
        if saturated {
            break;
        }
    }
    Ok((saturated, merged_out))
}

fn open_fastq_reader(path: &str) -> std::io::Result<Box<dyn BufRead + Send>> {
    let file = File::open(path)?;
    if path.ends_with(".gz") {
        Ok(Box::new(BufReader::with_capacity(
            1 << 20,
            MultiGzDecoder::new(file),
        )))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 20, file)))
    }
}

/// Pure-Rust streaming FASTQ/FASTQ.GZ extractor for uncaptured supplement candidates
/// (`0`-diff byte-for-byte parity with `_extract_uncaptured_fastq_for_supplement`, ~30x faster).
#[pyfunction]
pub fn fast_extract_uncaptured_fastq_for_supplement_py(
    py: Python<'_>,
    fq1_path: &str,
    fq2_path: &str,
    skip_qnames: Vec<String>,
    out_r1: &str,
    out_r2: &str,
) -> PyResult<usize> {
    let skip_set: FxHashSet<Vec<u8>> = skip_qnames.into_iter().map(String::into_bytes).collect();
    let fq1_s = fq1_path.to_string();
    let fq2_s = fq2_path.to_string();
    let o1_s = out_r1.to_string();
    let o2_s = out_r2.to_string();

    py.detach(|| -> std::io::Result<usize> {
        let mut r1 = open_fastq_reader(&fq1_s)?;
        let mut r2 = open_fastq_reader(&fq2_s)?;
        let mut w1 = BufWriter::with_capacity(1 << 20, File::create(&o1_s)?);
        let mut w2 = BufWriter::with_capacity(1 << 20, File::create(&o2_s)?);

        let mut h1 = Vec::with_capacity(256);
        let mut h2 = Vec::with_capacity(256);
        let mut s1 = Vec::with_capacity(256);
        let mut p1 = Vec::with_capacity(64);
        let mut q1 = Vec::with_capacity(256);
        let mut s2 = Vec::with_capacity(256);
        let mut p2 = Vec::with_capacity(64);
        let mut q2 = Vec::with_capacity(256);
        let mut written = 0_usize;

        loop {
            h1.clear();
            h2.clear();
            let n1 = r1.read_until(b'\n', &mut h1)?;
            let n2 = r2.read_until(b'\n', &mut h2)?;
            if n1 == 0 || n2 == 0 {
                break;
            }
            s1.clear();
            p1.clear();
            q1.clear();
            s2.clear();
            p2.clear();
            q2.clear();
            r1.read_until(b'\n', &mut s1)?;
            r1.read_until(b'\n', &mut p1)?;
            r1.read_until(b'\n', &mut q1)?;
            r2.read_until(b'\n', &mut s2)?;
            r2.read_until(b'\n', &mut p2)?;
            r2.read_until(b'\n', &mut q2)?;

            let hdr = if h1.first() == Some(&b'@') {
                &h1[1..]
            } else {
                &h1[..]
            };
            let first_tok = hdr
                .split(|&b| b.is_ascii_whitespace())
                .find(|t| !t.is_empty());
            let Some(mut qn) = first_tok else {
                continue;
            };
            if qn.ends_with(b"/1") || qn.ends_with(b"/2") {
                qn = &qn[..qn.len() - 2];
            }
            if skip_set.contains(qn) {
                continue;
            }

            fn trim_ws(buf: &[u8]) -> &[u8] {
                let mut a = 0;
                let mut b = buf.len();
                while a < b && buf[a].is_ascii_whitespace() {
                    a += 1;
                }
                while b > a && buf[b - 1].is_ascii_whitespace() {
                    b -= 1;
                }
                &buf[a..b]
            }

            let s1_t = trim_ws(&s1);
            let q1_t = trim_ws(&q1);
            let s2_t = trim_ws(&s2);
            let q2_t = trim_ws(&q2);

            w1.write_all(b"@")?;
            w1.write_all(qn)?;
            w1.write_all(b"\n")?;
            for &b in s1_t {
                w1.write_all(&[b.to_ascii_uppercase()])?;
            }
            w1.write_all(b"\n+\n")?;
            w1.write_all(q1_t)?;
            w1.write_all(b"\n")?;

            w2.write_all(b"@")?;
            w2.write_all(qn)?;
            w2.write_all(b"\n")?;
            for &b in s2_t {
                w2.write_all(&[b.to_ascii_uppercase()])?;
            }
            w2.write_all(b"\n+\n")?;
            w2.write_all(q2_t)?;
            w2.write_all(b"\n")?;
            written += 1;
        }
        w1.flush()?;
        w2.flush()?;
        Ok(written)
    })
    .map_err(|e| PyIOError::new_err(format!("FASTQ supplement extraction failed: {e}")))
}

/// PyO3 batch evaluator for `wasp2-map filter-remapped` & `wasp2-count` under `--variants {indel, joint}`.
#[pyfunction]
#[pyo3(signature = (clusters, fragments, constructor="twin5p", background_policy="marginalized", insert_qual=20, num_threads=4, decoy_windows_are_unidirectional=false, engine_config=None))]
pub fn evaluate_combinatorics_remap_batch_py(
    py: Python<'_>,
    clusters: &Bound<'_, PyList>,
    fragments: &Bound<'_, PyList>,
    constructor: &str,
    background_policy: &str,
    insert_qual: u8,
    num_threads: usize,
    decoy_windows_are_unidirectional: bool,
    engine_config: Option<&Bound<'_, PyDict>>,
) -> PyResult<Py<PyAny>> {
    let c_mode = CliIndelConstructor::parse(constructor).map_err(PyValueError::new_err)?;
    let bg_mode = CliBackgroundPolicy::parse(background_policy).map_err(PyValueError::new_err)?;
    let stage8_cfg = Stage8EngineConfig::from_py_dict_opt(engine_config)?;
    let rust_clusters = parse_clusters_from_py(clusters)?;

    let mut rust_frags = Vec::with_capacity(fragments.len());
    for item in fragments.iter() {
        let d = item.cast::<PyDict>()?;
        let qname: String = d
            .get_item("qname")?
            .ok_or_else(|| PyValueError::new_err("missing qname"))?
            .extract()?;
        let cluster_index: usize = d
            .get_item("cluster_index")?
            .ok_or_else(|| PyValueError::new_err("missing cluster_index"))?
            .extract()?;
        if cluster_index >= rust_clusters.len() {
            return Err(PyValueError::new_err("cluster_index out of bounds"));
        }
        let r1_s: String = d
            .get_item("r1_seq")?
            .ok_or_else(|| PyValueError::new_err("missing r1_seq"))?
            .extract()?;
        let r1_q: Vec<u8> = d
            .get_item("r1_qual")?
            .ok_or_else(|| PyValueError::new_err("missing r1_qual"))?
            .extract()?;
        let r2_s: String = d
            .get_item("r2_seq")?
            .ok_or_else(|| PyValueError::new_err("missing r2_seq"))?
            .extract()?;
        let r2_q: Vec<u8> = d
            .get_item("r2_qual")?
            .ok_or_else(|| PyValueError::new_err("missing r2_qual"))?
            .extract()?;
        let cycle_len: usize = match d.get_item("cycle_len")? {
            Some(v) => v.extract()?,
            None => r1_s.len().max(r2_s.len()),
        };
        let decoy_strs: Vec<String> = match d.get_item("decoy_windows")? {
            Some(v) => v.extract()?,
            None => Vec::new(),
        };
        let mapper_incomplete: bool = match d.get_item("mapper_search_incomplete")? {
            Some(v) => v.extract()?,
            None => false,
        };
        let frag_unidir: bool = match d.get_item("decoy_windows_are_unidirectional")? {
            Some(v) => v.extract()?,
            None => decoy_windows_are_unidirectional,
        };
        rust_frags.push(CliFragmentEvalInput {
            qname,
            cluster_index,
            r1_seq: r1_s.into_bytes().to_ascii_uppercase(),
            r1_qual: r1_q,
            r2_seq: r2_s.into_bytes().to_ascii_uppercase(),
            r2_qual: r2_q,
            cycle_len,
            decoy_windows: decoy_strs
                .into_iter()
                .map(|s| s.into_bytes().to_ascii_uppercase())
                .collect(),
            decoy_windows_are_unidirectional: frag_unidir,
            mapper_search_incomplete: mapper_incomplete,
        });
    }

    let n_threads = num_threads.clamp(1, 16);
    let evals: Vec<(String, String, String, Vec<FocalTargetVerdict>)> = py
        .detach(
            || -> Result<Vec<(String, String, String, Vec<FocalTargetVerdict>)>, String> {
                let pool = shared_rayon_pool(n_threads)?;
                Ok(pool.install(|| {
                    rust_frags
                        .par_iter()
                        .map(|f| {
                            let cl = &rust_clusters[f.cluster_index];
                            let vs = evaluate_fragment_on_cluster_with_config(
                                cl,
                                f,
                                c_mode,
                                bg_mode,
                                insert_qual,
                                &stage8_cfg,
                            );
                            (f.qname.clone(), cl.cluster_id.clone(), cl.chrom.clone(), vs)
                        })
                        .collect()
                }))
            },
        )
        .map_err(PyValueError::new_err)?;

    let out = PyList::empty(py);
    for (qn, cid, ch, vs) in evals {
        let row = PyDict::new(py);
        row.set_item("qname", qn)?;
        row.set_item("cluster_id", cid)?;
        row.set_item("chrom", ch)?;
        row.set_item("constructor", c_mode.code())?;
        row.set_item("background_policy", bg_mode.code())?;
        let v_list = PyList::empty(py);
        for v in vs {
            let vd = PyDict::new(py);
            vd.set_item("locus_id", v.locus_id)?;
            vd.set_item("accepted_1b", v.accepted_1b)?;
            vd.set_item("accepted_1a", v.accepted_1a)?;
            vd.set_item("call", v.call)?;
            vd.set_item("reason", v.reason)?;
            vd.set_item("log_odds_alt_vs_ref", v.log_odds_alt_vs_ref)?;
            vd.set_item("min_competitor_margin_nats", v.min_competitor_margin_nats)?;
            vd.set_item("best_ref_score", v.best_ref_score)?;
            vd.set_item("best_alt_score", v.best_alt_score)?;
            vd.set_item("best_obs_decoy_score", v.best_obs_decoy_score)?;
            vd.set_item("best_cf_decoy_score", v.best_cf_decoy_score)?;
            vd.set_item("distinct_queries", v.distinct_queries)?;
            vd.set_item("active_dag_paths", v.active_dag_paths)?;
            vd.set_item("haplotype_inferred_accepted", v.haplotype_inferred_accepted)?;
            vd.set_item("haplotype_inferred_call", v.haplotype_inferred_call)?;
            vd.set_item("haplotype_inferred_log_odds", v.haplotype_inferred_log_odds)?;
            v_list.append(vd)?;
        }
        row.set_item("verdicts", v_list)?;
        out.append(row)?;
    }
    Ok(out.unbind().into_any())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth_acgt(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed ^ 0x9E37_79B9_7F4A_7C15;
        let bases = *b"ACGT";
        (0..len)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                bases[(x & 3) as usize]
            })
            .collect()
    }

    #[test]
    fn cli_engine_handles_both_0_1_and_1_0_phasing_and_preserves_1a_subset_1b() {
        let ref_seq = synth_acgt(600, 77);
        let mut ins_alt = vec![ref_seq[280]];
        ins_alt.extend_from_slice(b"GTACGTACGTACG"); // 13 bp insertion
        let ref_base = vec![ref_seq[280]];

        // Donor phased `1|0` (`donor_gt = [1, 0]`): slot 0 is ALT, slot 1 is REF!
        let cluster = CliClusterSpec {
            cluster_id: "c0".to_string(),
            chrom: "chr10".to_string(),
            window_start0: 0,
            full_reference: ref_seq.clone(),
            sites: vec![MultiVariantSite {
                pos0: 280,
                alleles: vec![ref_base, ins_alt],
                donor_gt: [1, 0],
                phase_set: Some(1),
                is_held_out_truth_marker: false,
            }],
            focal_targets: vec![(0, "chr10:281:A:AGTACGTACGTACG".to_string())],
        };

        // Build actual ALT haplotype (slot 0) and draw both an enclosing pair (`1A`) and an interior pair (`1B-only`):
        let alt_hap = crate::active_dag::materialize_subwindow_sequence(
            &cluster.full_reference,
            0,
            0,
            600,
            &cluster.sites,
            &[1],
            iupac_union_byte,
        );
        // Enclosing 100 bp pair `[240..340)` on `alt_hap`:
        let r1_enc = alt_hap[240..340].to_vec();
        let r2_enc = revcomp(&alt_hap[310..410]);
        // Partial interior pair `[284..384)` starting 4 bp inside the 13 bp insertion (`1B-only`):
        let r1_int = alt_hap[284..384].to_vec();
        let r2_int = revcomp(&alt_hap[320..420]);

        for (idx, (r1, r2, expect_1a)) in [(r1_enc, r2_enc, true), (r1_int, r2_int, false)]
            .into_iter()
            .enumerate()
        {
            let prep = CliFragmentPrepInput {
                qname: format!("q_{idx}"),
                cluster_index: 0,
                r1_seq: r1.clone(),
                r1_qual: vec![35; 100],
                r2_seq: r2.clone(),
                r2_qual: vec![35; 100],
                cycle_len: 100,
            };
            let qs_twin =
                prepare_fragment_queries(&cluster, &prep, CliIndelConstructor::Twin5p, 20);
            assert_eq!(qs_twin.len(), 1);

            let eval_in = CliFragmentEvalInput {
                qname: format!("q_{idx}"),
                cluster_index: 0,
                r1_seq: r1,
                r1_qual: vec![35; 100],
                r2_seq: r2,
                r2_qual: vec![35; 100],
                cycle_len: 100,
                decoy_windows: vec![synth_acgt(400, 999)],
                decoy_windows_are_unidirectional: false,
                mapper_search_incomplete: false,
            };
            for policy in [
                CliBackgroundPolicy::Marginalized,
                CliBackgroundPolicy::RobustAgreement,
                CliBackgroundPolicy::Maximized,
            ] {
                let vs = evaluate_fragment_on_cluster(
                    &cluster,
                    &eval_in,
                    CliIndelConstructor::Twin5p,
                    policy,
                    20,
                );
                assert_eq!(vs.len(), 1);
                assert!(vs[0].accepted_1b);
                assert_eq!(vs[0].accepted_1a, expect_1a);
                assert_eq!(vs[0].call, "ALT");
                assert!(vs[0].log_odds_alt_vs_ref > 10.0);
            }
        }
    }

    #[test]
    fn test_compute_general_envelope_handles_snvs_mnvs_and_indels() {
        let flank_l = b"ACGTACGTAC";
        let flank_r = b"TTGGCCAATT";

        // 1 bp SNV (`lcp + lcs == min_len - 1`):
        let mut snv_r = flank_l.to_vec();
        snv_r.push(b'A');
        snv_r.extend_from_slice(flank_r);
        let mut snv_a = flank_l.to_vec();
        snv_a.push(b'G');
        snv_a.extend_from_slice(flank_r);
        let env_snv = compute_general_envelope(&snv_r, &snv_a);
        assert_eq!(env_snv.delta_abs, 0);
        assert_eq!(env_snv.env_start, 10);
        assert_eq!(env_snv.env_end_ref, 11);
        assert_eq!(env_snv.env_end_alt, 11);

        // 3 bp MNV (`lcp + lcs < min_len - 1`):
        let mut mnv_r = flank_l.to_vec();
        mnv_r.extend_from_slice(b"AAA");
        mnv_r.extend_from_slice(flank_r);
        let mut mnv_a = flank_l.to_vec();
        mnv_a.extend_from_slice(b"GGG");
        mnv_a.extend_from_slice(flank_r);
        let env_mnv = compute_general_envelope(&mnv_r, &mnv_a);
        assert_eq!(env_mnv.delta_abs, 0);
        assert_eq!(env_mnv.env_start, 10);
        assert_eq!(env_mnv.env_end_ref, 13);
        assert_eq!(env_mnv.env_end_alt, 13);

        // Pure homopolymer insertion (`lcp + lcs > min_len`):
        let mut ins_r = flank_l.to_vec();
        ins_r.extend_from_slice(b"AAAA");
        ins_r.extend_from_slice(flank_r);
        let mut ins_a = flank_l.to_vec();
        ins_a.extend_from_slice(b"AAAAAAA");
        ins_a.extend_from_slice(flank_r);
        let env_ins = compute_general_envelope(&ins_r, &ins_a);
        assert_eq!(env_ins.delta_abs, 3);
        assert_eq!(env_ins.env_start, 10);
        assert_eq!(env_ins.env_end_ref, 14);
        assert_eq!(env_ins.env_end_alt, 17);
    }
}
