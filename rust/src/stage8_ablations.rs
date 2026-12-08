#![forbid(unsafe_code)]
//! Stage 8C-8F Single-Factor & Combined Scientific Ablation Kernels (`stage8_ablations.rs`).
//!
//! Houses cleanly isolated, toggleable implementations of:
//! - **8D.1 (`enable_8d1_sym_frag`)**: Open-chromatin shrunk empirical insert-size KDE
//!   (`sigma_0 = 7.5 bp`, `beta = 0.03`, `sum_{L=25}^{2000} P_emp(L) == 1.0`) + `rmq_ell[2001][21]`
//!   Delta-symmetrized fragment-length log-prior `psi_sym(f0, r1 | a, Delta)` (`0`-ULP unbiased on
//!   homologous `L_lg = L_sh + Delta` shifts and `0`-ULP identical-sequence decoy neutral).
//! - **8D.2 (`enable_8d2_forward_quot`)**: `$2^{512}`-scaled `f64` 5'-anchored banded Forward (`B = 28`)
//!   with STR-valid tilted Myers upper bounds (`gamma_ext = ln 6`) and single-mate band-slice
//!   equivalence quotient `L_quot(R | W)` (`|S| <= 16` distinct 5' starts, `0` repeat-copy inflation).
//! - **8E.1 (`enable_8e1_haplotype_inferred`)**: Separate `--emit-haplotype-inferred` channel using
//!   the hierarchical focal-flip prior (`eps_flip >= 0.02 => |prior LLR| <= ln 49 = 3.892 < ln 100`
//!   plus mandatory `max_b |s_{1,b} - s_{0,b}| > 1e-6` direct indel evidence; default focal counts
//!   preserve `eps_sw == 0.50` unchanged).
//! - **8D.3 (`enable_8d3_repeat_hmm`)**: Shared-`L_eff = min(L_0, L_1)` 4-parameter period-`P`
//!   (`P in 1..=6`) autoregressive repeat Pair-HMM (`delta_rep in [1e-4, 0.015]`, `eps_ext in [0.08, 0.12]`,
//!   exact row-stochastic `P_I(q_i | q_{i-P}, Q_i) = (1 - zeta) P_Phred + zeta / 4`) + high-slip
//!   contraction-stutter abstention (`P_slip(s >= ceil(Delta/2)) > 5e-3`).

use std::collections::BTreeMap;
use std::sync::OnceLock;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::active_dag::{CompressedBackgroundPair, MultiVariantSite};
use crate::fast_kernels::{
    base_iupac_mask, free_end_viterbi_spans_localized_fast, iupac_compatible,
    myers_semiglobal_min_edits, viterbi_mate_upper_bound,
};

// Inlined 2^512-scaled 5'-anchored banded Forward Pair-HMM kernel

#[derive(Clone, Copy, Debug)]
struct PhredLinEntry {
    p_hit: f64,
    p_hit_k2: f64,
    p_hit_k3: f64,
    p_hit_k4: f64,
    p_mis: f64,
}

fn phred_lin_lut() -> &'static [PhredLinEntry; 256] {
    static LUT: OnceLock<[PhredLinEntry; 256]> = OnceLock::new();
    LUT.get_or_init(|| {
        std::array::from_fn(|q_raw| {
            let q = (q_raw as u8).clamp(2, 60);
            let eps = 10.0_f64.powf(-(q as f64) / 10.0);
            PhredLinEntry {
                p_hit: 1.0 - eps,
                p_hit_k2: (3.0 - 2.0 * eps) / 6.0,
                p_hit_k3: (3.0 - eps) / 9.0,
                p_hit_k4: 0.25,
                p_mis: eps / 3.0,
            }
        })
    })
}

#[inline]
fn iupac_emit_lin(query_base: u8, hap_base: u8, pe: &PhredLinEntry) -> f64 {
    let qu = query_base.to_ascii_uppercase();
    if !matches!(qu, b'A' | b'C' | b'G' | b'T') {
        return pe.p_hit_k4;
    }
    if matches!(
        hap_base,
        b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'
    ) {
        return if qu == hap_base.to_ascii_uppercase() {
            pe.p_hit
        } else {
            pe.p_mis
        };
    }
    if matches!(
        hap_base,
        b'r' | b'y' | b's' | b'w' | b'k' | b'm' | b'b' | b'd' | b'h' | b'v'
    ) {
        return if iupac_compatible(qu, hap_base) {
            pe.p_hit
        } else {
            pe.p_mis
        };
    }
    let q_mask = base_iupac_mask(qu);
    let h_mask = base_iupac_mask(hap_base);
    match h_mask.count_ones() {
        1 => {
            if (q_mask & h_mask) != 0 {
                pe.p_hit
            } else {
                pe.p_mis
            }
        }
        2 => {
            if (q_mask & h_mask) != 0 {
                pe.p_hit_k2
            } else {
                pe.p_mis
            }
        }
        3 => {
            if (q_mask & h_mask) != 0 {
                pe.p_hit_k3
            } else {
                pe.p_mis
            }
        }
        _ => pe.p_hit_k4,
    }
}

/// `$2^{512}`-scaled banded (`B = 28` default) 5'-anchored Forward log-likelihood `ln P(query | haplotype, f0)`.
pub(crate) fn forward_5p_anchored_2p512_banded(
    query: &[u8],
    qualities: &[u8],
    haplotype: &[u8],
    f0: usize,
    band: usize,
) -> f64 {
    let n = query.len();
    if n == 0 || query.len() != qualities.len() {
        return f64::NEG_INFINITY;
    }
    let m = haplotype.len();
    if m == 0 || f0 >= m {
        return (n as f64) * 0.25_f64.ln();
    }
    let lut = phred_lin_lut();
    let t_stay = 1.0_f64 - 2.0e-4;
    let t_open = 1.0e-4_f64;
    let t_ext = 0.1_f64;
    let t_close = 0.9_f64;

    let max_col = (f0 + n + band + 2).min(m);
    let min_col = (f0 + 1).saturating_sub(band).max(1);
    let span_cols = max_col - min_col + 2;

    let mut m_prev = vec![0.0_f64; span_cols];
    let mut i_prev = vec![0.0_f64; span_cols];
    let mut m_cur = vec![0.0_f64; span_cols];
    let mut i_cur = vec![0.0_f64; span_cols];
    let mut d_row = vec![0.0_f64; span_cols];
    let mut o_prev = 0.0_f64;
    let mut scale_shifts: i32 = 0;

    let pe0 = &lut[qualities[0] as usize];
    m_prev[(f0 + 1) - min_col + 1] = iupac_emit_lin(query[0], haplotype[f0], pe0);

    for row_i in 1..n {
        let base = query[row_i];
        let pe = &lut[qualities[row_i] as usize];
        let center = f0 + row_i + 1;
        let j_lo = center.saturating_sub(band).max(min_col);
        let j_hi = (center + band).min(max_col);
        let prev_lo = (center - 1).saturating_sub(band).max(min_col);
        let prev_hi = (center - 1 + band).min(max_col);

        for k in (j_lo - min_col + 1)..=(j_hi - min_col + 1) {
            m_cur[k] = 0.0;
            i_cur[k] = 0.0;
            d_row[k] = 0.0;
        }

        let d_lo = j_lo.max(2);
        for j in d_lo..=j_hi {
            let kj = j - min_col + 1;
            let prev_m = if j > prev_lo && j - 1 <= prev_hi {
                m_prev[kj - 1]
            } else {
                0.0
            };
            let prev_d = if j > d_lo { d_row[kj - 1] } else { 0.0 };
            d_row[kj] = prev_m * t_open + prev_d * t_ext;
        }

        let mut pre_o = o_prev;
        if j_hi == m && m >= prev_lo && m <= prev_hi {
            let km = m - min_col + 1;
            pre_o += m_prev[km] * (t_stay + t_open) + i_prev[km] * t_close;
        }
        if j_hi == m {
            let km = m - min_col + 1;
            pre_o += d_row[km];
        }
        let mut o_cur = pre_o * 0.25;
        let mut row_max = o_cur;

        for j in j_lo..=j_hi {
            let kj = j - min_col + 1;
            let pm_same = if j >= prev_lo && j <= prev_hi {
                m_prev[kj]
            } else {
                0.0
            };
            let pi_same = if j >= prev_lo && j <= prev_hi {
                i_prev[kj]
            } else {
                0.0
            };
            let ic = (pm_same * t_open + pi_same * t_ext) * 0.25;
            i_cur[kj] = ic;
            if ic > row_max {
                row_max = ic;
            }
            if j >= 2 {
                let pm_diag = if j > prev_lo && j - 1 <= prev_hi {
                    m_prev[kj - 1]
                } else {
                    0.0
                };
                let pi_diag = if j > prev_lo && j - 1 <= prev_hi {
                    i_prev[kj - 1]
                } else {
                    0.0
                };
                let pd_diag = if j > d_lo { d_row[kj - 1] } else { 0.0 };
                let pre_m = pm_diag * t_stay + pi_diag * t_close + pd_diag * t_close;
                if pre_m > 0.0 {
                    let mc = pre_m * iupac_emit_lin(base, haplotype[j - 1], pe);
                    m_cur[kj] = mc;
                    if mc > row_max {
                        row_max = mc;
                    }
                }
            }
        }

        if row_max > 0.0 && row_max < DOWN_SCALE_THRESH {
            for k in (j_lo - min_col + 1)..=(j_hi - min_col + 1) {
                m_cur[k] *= UP_SCALE_FACTOR;
                i_cur[k] *= UP_SCALE_FACTOR;
            }
            o_cur *= UP_SCALE_FACTOR;
            scale_shifts -= 1;
        }

        for k in (prev_lo - min_col + 1)..=(prev_hi - min_col + 1) {
            m_prev[k] = 0.0;
            i_prev[k] = 0.0;
        }
        std::mem::swap(&mut m_prev, &mut m_cur);
        std::mem::swap(&mut i_prev, &mut i_cur);
        o_prev = o_cur;
    }

    let final_center = f0 + n;
    let f_lo = final_center.saturating_sub(band).max(min_col);
    let f_hi = (final_center + band).min(max_col);
    let mut total = o_prev;
    for j in f_lo..=f_hi {
        let kj = j - min_col + 1;
        total += m_prev[kj] + i_prev[kj];
    }
    if total <= 0.0 {
        f64::NEG_INFINITY
    } else {
        total.ln() + (scale_shifts as f64) * LN_2_TIMES_512
    }
}

const MIN_SPAN: usize = 25;
const MAX_SPAN: usize = 1050;
const KDE_MAX_L: usize = 2000;
const MAX_CANDIDATE_STARTS: usize = 8;
const FORWARD_BAND: usize = 28;
const DOWN_SCALE_THRESH: f64 = 7.458_340_731_200_207e-155; // 2^-512
const UP_SCALE_FACTOR: f64 = 1.340_780_792_994_259_7e154; // 2^512
const LN_2_TIMES_512: f64 = 354.891_356_446_692;
#[allow(dead_code)]
const LN_6: f64 = 1.791_759_469_228_055; // STR-valid tilted Myers per-edit bound gamma_ext = ln(6)

#[derive(Clone, Copy, Debug)]
pub struct RepeatHmmParams {
    pub logit_base: f64,
    pub slope_per_unit: f64,
    pub eps_ext: f64,
    pub zeta_ar: f64,
    pub stutter_abstain_thresh: f64,
}

impl Default for RepeatHmmParams {
    fn default() -> Self {
        Self {
            logit_base: -8.6,
            slope_per_unit: 0.30,
            eps_ext: 0.10,
            zeta_ar: 0.08,
            stutter_abstain_thresh: 5.0e-3,
        }
    }
}

#[derive(Clone, Debug)]
pub struct SymFragKdeTable {
    /// Centered log-PMF `ell_centered[L] = ln P_emp(L) - max_{L'} ln P_emp(L') <= 0` for `L in 0..=2000`.
    #[allow(dead_code)]
    pub ell_centered: Box<[f64; KDE_MAX_L + 1]>,
    /// Precomputed range-max table `rmq_ell[L][d] = max_{u in 0..=d} ell_centered[(L + u).min(2000)]`.
    pub rmq_ell: Box<[[f64; 21]; KDE_MAX_L + 1]>,
}

impl SymFragKdeTable {
    pub fn from_log_pmf(log_pmf: &[f64]) -> Result<Self, String> {
        if log_pmf.len() != KDE_MAX_L + 1 {
            return Err(format!(
                "emp_log_pmf must have length {}, got {}",
                KDE_MAX_L + 1,
                log_pmf.len()
            ));
        }
        let mut max_lp = f64::NEG_INFINITY;
        for &v in &log_pmf[MIN_SPAN..=KDE_MAX_L] {
            if v > max_lp {
                max_lp = v;
            }
        }
        if !max_lp.is_finite() {
            return Err("emp_log_pmf has no finite entries in 25..=1050".to_string());
        }
        let mut ell = Box::new([f64::NEG_INFINITY; KDE_MAX_L + 1]);
        for l in MIN_SPAN..=KDE_MAX_L {
            ell[l] = (log_pmf[l] - max_lp).max(-8.0);
        }
        let mut rmq = Box::new([[f64::NEG_INFINITY; 21]; KDE_MAX_L + 1]);
        for (l, rmq_row) in rmq.iter_mut().enumerate() {
            let mut cur = f64::NEG_INFINITY;
            for (d, cell) in rmq_row.iter_mut().enumerate() {
                let idx = (l + d).min(KDE_MAX_L);
                if ell[idx] > cur {
                    cur = ell[idx];
                }
                *cell = cur;
            }
        }
        Ok(Self {
            ell_centered: ell,
            rmq_ell: rmq,
        })
    }

    #[inline]
    pub fn psi_from_eq_short(&self, l_eq_sh: usize, delta: usize) -> f64 {
        let d = delta.min(20);
        let l = l_eq_sh.clamp(MIN_SPAN, KDE_MAX_L);
        self.rmq_ell[l][d]
    }
}

/// Builds a normalized open-chromatin shrunk empirical insert-size log-PMF (`L in 0..=2000`):
/// - Gaussian smoothing kernel `sigma_0 = 7.5 bp` (suppressing `10.5 bp` nucleosomal helical pitch ripples),
/// - Open-chromatin uniform shrinkage `beta = 0.03` over `25..=1050`,
/// - Exact normalization `sum_{L=25}^{2000} P_emp(L) == 1.0`.
pub fn fit_shrunk_empirical_isize_log_pmf(
    isizes: &[usize],
    sigma0: f64,
    beta: f64,
) -> [f64; KDE_MAX_L + 1] {
    let sig = sigma0.max(1.0);
    let b_mix = beta.clamp(1.0e-4, 0.50);
    let mut counts = [0.0_f64; KDE_MAX_L + 1];
    let mut n_valid = 0_usize;
    for &x in isizes {
        if (MIN_SPAN..=KDE_MAX_L).contains(&x) {
            counts[x] += 1.0;
            n_valid += 1;
        }
    }
    let mut kde = [0.0_f64; KDE_MAX_L + 1];
    if n_valid == 0 {
        // Uninformative uniform fallback over `25..=1050`:
        let u = 1.0 / ((MAX_SPAN - MIN_SPAN + 1) as f64);
        let mut out = [f64::NEG_INFINITY; KDE_MAX_L + 1];
        for slot in out.iter_mut().take(MAX_SPAN + 1).skip(MIN_SPAN) {
            *slot = u.ln();
        }
        let tail = 1.0e-9_f64;
        let mut sum_p = 0.0;
        for (l, slot) in kde.iter_mut().enumerate().skip(MIN_SPAN) {
            let p = if l <= MAX_SPAN { u } else { tail };
            *slot = p;
            sum_p += p;
        }
        for l in MIN_SPAN..=KDE_MAX_L {
            out[l] = (kde[l] / sum_p).ln();
        }
        return out;
    }

    let rad = (5.0 * sig).ceil() as isize;
    let inv_2s2 = 0.5 / (sig * sig);
    let mut kde_sum = 0.0_f64;
    for (l, kde_slot) in kde.iter_mut().enumerate().skip(MIN_SPAN) {
        let mut acc = 0.0_f64;
        let lo = (l as isize - rad).max(MIN_SPAN as isize) as usize;
        let hi = (l as isize + rad).min(KDE_MAX_L as isize) as usize;
        for (x, &c) in counts.iter().enumerate().take(hi + 1).skip(lo) {
            if c > 0.0 {
                let d = (l as f64) - (x as f64);
                acc += c * (-d * d * inv_2s2).exp();
            }
        }
        *kde_slot = acc;
        kde_sum += acc;
    }
    if kde_sum <= 0.0 {
        kde_sum = 1.0;
    }

    let span_support = (MAX_SPAN - MIN_SPAN + 1) as f64;
    let mut raw_p = [0.0_f64; KDE_MAX_L + 1];
    let mut tot_p = 0.0_f64;
    for l in MIN_SPAN..=KDE_MAX_L {
        let p_kde = kde[l] / kde_sum;
        let p_uni = if l <= MAX_SPAN {
            1.0 / span_support
        } else {
            1.0e-6 / ((KDE_MAX_L - MAX_SPAN) as f64)
        };
        let p = (1.0 - b_mix) * p_kde + b_mix * p_uni;
        raw_p[l] = p;
        tot_p += p;
    }

    let mut out = [f64::NEG_INFINITY; KDE_MAX_L + 1];
    for l in MIN_SPAN..=KDE_MAX_L {
        out[l] = (raw_p[l] / tot_p).ln();
    }
    out
}

#[derive(Clone, Debug, Default)]
pub struct Stage8EngineConfig {
    pub enable_8d1_sym_frag: bool,
    pub sym_frag_kde: Option<SymFragKdeTable>,
    pub enable_8d2_forward_quot: bool,
    pub enable_8e1_haplotype_inferred: bool,
    pub phase_flip_floor: f64,
    pub enable_8d3_repeat_hmm: bool,
    pub repeat_params: RepeatHmmParams,
    pub enable_9c1a_obs_cutoff_fix: bool,
    pub enable_9c2_focal_distal_partition: bool,
}

impl Stage8EngineConfig {
    #[allow(dead_code)]
    pub fn is_baseline_8r2(&self) -> bool {
        !self.enable_8d1_sym_frag
            && !self.enable_8d2_forward_quot
            && !self.enable_8e1_haplotype_inferred
            && !self.enable_8d3_repeat_hmm
            && !self.enable_9c1a_obs_cutoff_fix
            && !self.enable_9c2_focal_distal_partition
    }

    pub fn from_py_dict_opt(opt: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        let Some(d) = opt else {
            return Ok(Self::default());
        };
        let enable_8d1 = d
            .get_item("enable_8d1_sym_frag")?
            .map(|v| v.extract::<bool>())
            .transpose()?
            .unwrap_or(false);
        let sym_frag_kde = if let Some(arr_obj) = d.get_item("emp_log_pmf")? {
            if arr_obj.is_none() {
                None
            } else {
                let vec_f: Vec<f64> = arr_obj.extract()?;
                Some(SymFragKdeTable::from_log_pmf(&vec_f).map_err(PyValueError::new_err)?)
            }
        } else {
            None
        };
        let enable_8d2 = d
            .get_item("enable_8d2_forward_quot")?
            .map(|v| v.extract::<bool>())
            .transpose()?
            .unwrap_or(false);
        let enable_8e1 = d
            .get_item("enable_8e1_haplotype_inferred")?
            .map(|v| v.extract::<bool>())
            .transpose()?
            .unwrap_or(false);
        let phase_flip_floor = d
            .get_item("phase_flip_floor")?
            .map(|v| v.extract::<f64>())
            .transpose()?
            .unwrap_or(0.02)
            .clamp(0.02, 0.50);
        let enable_8d3 = d
            .get_item("enable_8d3_repeat_hmm")?
            .map(|v| v.extract::<bool>())
            .transpose()?
            .unwrap_or(false);

        let mut rp = RepeatHmmParams::default();
        if let Some(v) = d.get_item("repeat_logit_base")? {
            if !v.is_none() {
                rp.logit_base = v.extract()?;
            }
        }
        if let Some(v) = d.get_item("repeat_slope_per_unit")? {
            if !v.is_none() {
                rp.slope_per_unit = v.extract()?;
            }
        }
        if let Some(v) = d.get_item("repeat_eps_ext")? {
            if !v.is_none() {
                rp.eps_ext = v.extract::<f64>()?.clamp(0.08, 0.12);
            }
        }
        if let Some(v) = d.get_item("repeat_zeta_ar")? {
            if !v.is_none() {
                rp.zeta_ar = v.extract::<f64>()?.clamp(0.01, 0.50);
            }
        }
        if let Some(v) = d.get_item("repeat_stutter_abstain_thresh")? {
            if !v.is_none() {
                rp.stutter_abstain_thresh = v.extract::<f64>()?.clamp(1.0e-5, 0.10);
            }
        }

        let enable_9c1a = d
            .get_item("enable_9c1a_obs_cutoff_fix")?
            .map(|v| v.extract::<bool>())
            .transpose()?
            .unwrap_or(false);
        let enable_9c2 = d
            .get_item("enable_9c2_focal_distal_partition")?
            .map(|v| v.extract::<bool>())
            .transpose()?
            .unwrap_or(false);

        Ok(Self {
            enable_8d1_sym_frag: enable_8d1,
            sym_frag_kde,
            enable_8d2_forward_quot: enable_8d2,
            enable_8e1_haplotype_inferred: enable_8e1,
            phase_flip_floor,
            enable_8d3_repeat_hmm: enable_8d3,
            repeat_params: rp,
            enable_9c1a_obs_cutoff_fix: enable_9c1a,
            enable_9c2_focal_distal_partition: enable_9c2,
        })
    }
}

#[inline]
fn revcomp_local(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            b'R' => b'Y',
            b'Y' => b'R',
            b'S' => b'S',
            b'W' => b'W',
            b'K' => b'M',
            b'M' => b'K',
            b'B' => b'V',
            b'V' => b'B',
            b'D' => b'H',
            b'H' => b'D',
            b'r' => b'y',
            b'y' => b'r',
            b's' => b's',
            b'w' => b'w',
            b'k' => b'm',
            b'm' => b'k',
            b'b' => b'v',
            b'v' => b'b',
            b'd' => b'h',
            b'h' => b'd',
            _ => b'N',
        })
        .collect()
}

/// Computes the canonical shorter-allele-equivalent physical span `L_eq_sh` and shift `w_used in 0..=delta`
/// for placement `(f0, r1)` on `hap` given shared envelope `[e0, e1_cur)` vs `[e0, e1_other)`.
#[inline]
pub fn canonical_short_equiv_span(
    f0: usize,
    r1: usize,
    e0: usize,
    e1_cur: usize,
    e1_other: usize,
) -> (usize, usize, usize) {
    let raw_l = r1.saturating_sub(f0);
    let len_cur = e1_cur.saturating_sub(e0);
    let len_oth = e1_other.saturating_sub(e0);
    let delta = len_cur.abs_diff(len_oth);
    if len_cur <= len_oth || delta == 0 || r1 <= e0 || f0 >= e1_cur {
        return (raw_l, 0, delta);
    }
    let ov = r1.min(e1_cur).saturating_sub(f0.max(e0));
    let w = ov.saturating_sub(len_oth).min(delta);
    let eq_sh = raw_l.saturating_sub(w).max(MIN_SPAN);
    (eq_sh, w, delta)
}

/// Provably admissible mate upper bound for Stage 8 decoy pruning across `8D.1`, `8D.2`, and `8D.3` (`[HIGH-1]`).
/// Accounts simultaneously for:
/// 1. 3' overhang/adapter exit (`O` state at `ln(0.25) = -1.386294` per base with `0` gap-open penalty),
/// 2. `0`-query-consuming target deletions (`del_open + (d - 1) * del_ext`),
/// 3. Low-Phred bases where `0.25 > p_hit` or `p_mis > p_hit`, and
/// 4. Banded Forward path sum (`ln(n + 1)`) + `L_quot` equivalence-class multiplicity (`ln(8)`).
#[inline]
pub fn stage8_mate_upper_bound(qual: &[u8], min_edits: usize, cfg: &Stage8EngineConfig) -> f64 {
    if !cfg.enable_8d2_forward_quot && !cfg.enable_8d3_repeat_hmm {
        // Pure `8D.1`: `psi_sym <= 0.0`, so `viterbi_mate_upper_bound` is 100% exact & lossless (`V1`):
        return viterbi_mate_upper_bound(qual, min_edits);
    }
    let ln_025 = -1.386_294_361_119_890_6_f64;
    let ln_8 = 16.0_f64.ln();
    let lut = lin_lut();

    let mut zero_sc = 0.0_f64;
    let mut min_step = 1.386_294_361_119_890_6_f64;
    for &q in qual {
        let pe = &lut[q as usize];
        let l_hit = pe.p_hit.ln();
        let l_mis = pe.p_mis.ln();
        let best_b = l_hit.max(l_mis).max(ln_025);
        zero_sc += best_b;
        let sub_pen = (best_b - l_mis).max(0.0);
        let ovh_pen = (best_b - ln_025).max(0.0);
        let step_b = sub_pen.min(ovh_pen);
        if step_b < min_step {
            min_step = step_b;
        }
    }
    let slack = ln_8 + ((qual.len() + 1) as f64).ln() + 1.0e-6;
    if min_edits == 0 {
        return (zero_sc + slack).min(ln_8);
    }

    let query_edit_sc = zero_sc - (min_edits as f64) * min_step;
    let (del_open, del_ext) = if cfg.enable_8d3_repeat_hmm {
        // Maximum `delta_rep <= 0.015` => `-ln(0.015) = 4.1997`:
        (
            -0.015_f64.ln(),
            -(cfg.repeat_params.eps_ext.clamp(1.0e-6, 0.5)).ln(),
        )
    } else {
        (9.210_340_371_976_182, 2.302_585_092_994_045_5)
    };
    let del_edit_sc = zero_sc - (del_open + ((min_edits - 1) as f64) * del_ext);
    (query_edit_sc.max(del_edit_sc) + slack).min(ln_8)
}

/// Collects up to `max_k` Myers semiglobal local-minimum 5' anchor starts `s0 = end_pos.saturating_sub(q.len())`,
/// ensuring 3'-overhanging (`O`-state) and multi-indel repeat starts are never missed when B3 Viterbi is lower.
fn augment_with_myers_5p_starts(
    query: &[u8],
    target: &[u8],
    max_k: usize,
    starts: &mut Vec<usize>,
) {
    let n = query.len();
    let m = target.len();
    if n == 0 || n > 320 || m == 0 {
        return;
    }
    let mut peq = [[0_u64; 5]; 16];
    for (idx, &qb) in query.iter().enumerate() {
        let qm = crate::fast_kernels::base_iupac_mask(qb) as usize;
        let word = idx >> 6;
        let bit = 1_u64 << (idx & 63);
        for (t_mask, peq_slot) in peq.iter_mut().enumerate().skip(1) {
            if (qm & t_mask) != 0 {
                peq_slot[word] |= bit;
            }
        }
    }
    let n_words = n.div_ceil(64);
    let last_w = n_words - 1;
    let last_bit = 1_u64 << ((n - 1) & 63);
    let mut valid_mask = [u64::MAX; 5];
    let rem = n & 63;
    if rem != 0 {
        valid_mask[last_w] = (1_u64 << rem) - 1;
    }
    let mut pv = valid_mask;
    let mut mv = [0_u64; 5];
    let mut score = n as u32;
    let mut cands: Vec<(u32, usize)> = Vec::with_capacity(16);

    for (j, &tb) in target.iter().enumerate() {
        let tm = (crate::fast_kernels::base_iupac_mask(tb) & 0x0F) as usize;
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
            let next_ph = ph >> 63;
            let next_mh = mh >> 63;
            let ph_s = (ph << 1) | ph_carry;
            let mh_s = (mh << 1) | mh_carry;
            ph_carry = next_ph;
            mh_carry = next_mh;
            mv[w] = (ph_s & xv) & valid_mask[w];
            pv[w] = (mh_s | !(xv | ph_s)) & valid_mask[w];
        }
        let s0 = (j + 1).saturating_sub(n);
        let mut merged = false;
        for item in &mut cands {
            if s0.abs_diff(item.1) < 8 {
                if score < item.0 {
                    *item = (score, s0);
                }
                merged = true;
                break;
            }
        }
        if !merged {
            cands.push((score, s0));
        }
    }
    // Also probe 3'-overhang starts near `m - n + k` (`k in 1..=16`):
    let ovh_base = m.saturating_sub(n);
    for k in [0_usize, 4, 8, 12, 16] {
        let s0_ovh = (ovh_base + k).min(m.saturating_sub(1));
        if !cands.iter().any(|x| x.1 == s0_ovh) {
            cands.push((n as u32, s0_ovh));
        }
    }
    cands.sort_unstable_by_key(|x| (x.0, x.1));
    for &(_ed, s0) in cands.iter().take(max_k) {
        if !starts.contains(&s0) {
            starts.push(s0);
        }
    }
}

#[inline]
fn logsumexp_slice(vals: &[f64]) -> f64 {
    let mut m = f64::NEG_INFINITY;
    for &v in vals {
        if v > m {
            m = v;
        }
    }
    if !m.is_finite() {
        return f64::NEG_INFINITY;
    }
    let mut s = 0.0_f64;
    for &v in vals {
        if v.is_finite() {
            s += (v - m).exp();
        }
    }
    m + s.ln()
}

// ============================================================================
// 8D.3: Autoregressive Period-P Repeat Detector & `$2^{512}`-Scaled Kernel
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct DetectedRepeatTract {
    pub period: usize,
    pub r_lo: usize,
    pub r_hi: usize,
    pub shared_l_eff: usize,
}

/// Detects whether the focal indel envelope `[e0, e1_cur)` vs `[e0, e1_other)` sits in a tandem repeat
/// of minimal period `P in 1..=6` with shared effective tract length `L_eff = min(L_cur, L_other) >= max(6, 2*P)`.
pub fn detect_focal_repeat_tract(
    hap_cur: &[u8],
    hap_other: &[u8],
    e0: usize,
    e1_cur: usize,
    e1_other: usize,
) -> Option<DetectedRepeatTract> {
    if e0 >= hap_cur.len() || e0 >= hap_other.len() {
        return None;
    }
    let measure_tract = |seq: &[u8], env0: usize, env1: usize, p: usize| -> (usize, usize) {
        let try_seed = |seed: usize| -> (usize, usize) {
            if seed + p > seq.len() {
                return (seed, seed);
            }
            let motif = &seq[seed..seed + p];
            if !motif
                .iter()
                .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
            {
                return (seed, seed);
            }
            let mut lo = seed;
            while lo > 0 {
                let prev = seq[lo - 1].to_ascii_uppercase();
                let exp = motif[(p - 1) - ((seed - lo) % p)].to_ascii_uppercase();
                if prev == exp {
                    lo -= 1;
                } else {
                    break;
                }
            }
            let mut hi = seed + p;
            while hi < seq.len() {
                let cur = seq[hi].to_ascii_uppercase();
                let exp = motif[(hi - seed) % p].to_ascii_uppercase();
                if cur == exp {
                    hi += 1;
                } else {
                    break;
                }
            }
            (lo, hi)
        };
        let s_left = env0.min(seq.len().saturating_sub(1));
        let s_right = env1.min(seq.len()).saturating_sub(p);
        let (lo1, hi1) = try_seed(s_left);
        let (lo2, hi2) = try_seed(s_right);
        let cov1 = lo1 <= env0 && hi1 >= env1.min(seq.len());
        let cov2 = lo2 <= env0 && hi2 >= env1.min(seq.len());
        match (cov1, cov2) {
            (true, true) => {
                if (hi2 - lo2) > (hi1 - lo1) {
                    (lo2, hi2)
                } else {
                    (lo1, hi1)
                }
            }
            (true, false) => (lo1, hi1),
            (false, true) => (lo2, hi2),
            (false, false) => (lo1, hi1),
        }
    };

    for p in 1..=6 {
        let (lo_c, hi_c) = measure_tract(hap_cur, e0, e1_cur, p);
        let (lo_o, hi_o) = measure_tract(hap_other, e0, e1_other, p);
        let l_c = hi_c.saturating_sub(lo_c);
        let l_o = hi_o.saturating_sub(lo_o);
        let l_eff = l_c.min(l_o);
        if l_eff >= (2 * p).max(6)
            && lo_c <= e0
            && hi_c >= e1_cur.min(hap_cur.len())
            && lo_o <= e0
            && hi_o >= e1_other.min(hap_other.len())
        {
            return Some(DetectedRepeatTract {
                period: p,
                r_lo: lo_c,
                r_hi: hi_c,
                shared_l_eff: l_eff,
            });
        }
    }
    None
}

/// Checks the `8D.3b` high-slip contraction-stutter abstention condition:
/// `P_slip(s >= ceil(Delta / 2) | L_lg, P) > stutter_abstain_thresh`.
pub fn should_abstain_high_slip_stutter(
    tract_cur: DetectedRepeatTract,
    _e0: usize,
    e1_cur: usize,
    e1_other: usize,
    params: &RepeatHmmParams,
) -> bool {
    if tract_cur.period > 2 {
        return false;
    }
    let delta = e1_cur.abs_diff(e1_other);
    if delta == 0 {
        return false;
    }
    let l_lg = tract_cur.shared_l_eff + delta;
    let units_lg = (l_lg as f64) / (tract_cur.period as f64);
    let z = params.logit_base + params.slope_per_unit * units_lg;
    let delta_lg = (1.0 / (1.0 + (-z).exp())).clamp(1.0e-4, 0.015);
    let half_steps = delta.div_ceil(2);
    let p_slip = delta_lg * params.eps_ext.powi((half_steps.saturating_sub(1)) as i32);
    p_slip > params.stutter_abstain_thresh
}

#[derive(Clone, Copy, Debug)]
struct LinLutEntry {
    p_hit: f64,
    p_hit_k2: f64,
    p_hit_k3: f64,
    p_hit_k4: f64,
    p_mis: f64,
}

fn lin_lut() -> &'static [LinLutEntry; 256] {
    static LUT: OnceLock<[LinLutEntry; 256]> = OnceLock::new();
    LUT.get_or_init(|| {
        std::array::from_fn(|q_raw| {
            let q = (q_raw as u8).clamp(2, 60);
            let eps = 10.0_f64.powf(-(q as f64) / 10.0);
            LinLutEntry {
                p_hit: 1.0 - eps,
                p_hit_k2: (3.0 - 2.0 * eps) / 6.0,
                p_hit_k3: (3.0 - eps) / 9.0,
                p_hit_k4: 0.25,
                p_mis: eps / 3.0,
            }
        })
    })
}

#[inline]
fn emit_lin(query_base: u8, hap_base: u8, pe: &LinLutEntry) -> f64 {
    let qu = query_base.to_ascii_uppercase();
    if !matches!(qu, b'A' | b'C' | b'G' | b'T') {
        return pe.p_hit_k4;
    }
    if matches!(
        hap_base,
        b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'
    ) {
        return if qu == hap_base.to_ascii_uppercase() {
            pe.p_hit
        } else {
            pe.p_mis
        };
    }
    if matches!(
        hap_base,
        b'r' | b'y' | b's' | b'w' | b'k' | b'm' | b'b' | b'd' | b'h' | b'v'
    ) {
        return if iupac_compatible(qu, hap_base) {
            pe.p_hit
        } else {
            pe.p_mis
        };
    }
    let q_mask = base_iupac_mask(qu);
    let h_mask = base_iupac_mask(hap_base);
    match h_mask.count_ones() {
        1 => {
            if (q_mask & h_mask) != 0 {
                pe.p_hit
            } else {
                pe.p_mis
            }
        }
        2 => {
            if (q_mask & h_mask) != 0 {
                pe.p_hit_k2
            } else {
                pe.p_mis
            }
        }
        3 => {
            if (q_mask & h_mask) != 0 {
                pe.p_hit_k3
            } else {
                pe.p_mis
            }
        }
        _ => pe.p_hit_k4,
    }
}

/// `$2^{512}`-scaled banded (`B = 28`) 5'-anchored Forward log-likelihood with autoregressive
/// period-`P` insertion emission `P_I(q_i | q_{i-P}, Q_i) = (1 - zeta) P_Phred + zeta / 4`
/// and shared-`L_eff` repeat gap rates (`sum_{q in Sigma^n} P(q | H, f0) == 1.0` preserved!).
pub fn forward_5p_anchored_repeat_ar_banded(
    query: &[u8],
    qualities: &[u8],
    haplotype: &[u8],
    f0: usize,
    band: usize,
    tract: Option<DetectedRepeatTract>,
    params: &RepeatHmmParams,
) -> f64 {
    let Some(tr) = tract else {
        return forward_5p_anchored_2p512_banded(query, qualities, haplotype, f0, band);
    };
    let n = query.len();
    if n == 0 || query.len() != qualities.len() {
        return f64::NEG_INFINITY;
    }
    let m = haplotype.len();
    if m == 0 || f0 >= m {
        return (n as f64) * 0.25_f64.ln();
    }

    let units = (tr.shared_l_eff as f64) / (tr.period as f64);
    let z = params.logit_base + params.slope_per_unit * units;
    let delta_rep = (1.0 / (1.0 + (-z).exp())).clamp(1.0e-4, 0.015);
    let t_open_base = 1.0e-4_f64;
    let t_ext_base = 0.1_f64;
    let t_close_base = 0.9_f64;
    let t_ext_rep = params.eps_ext.clamp(0.08, 0.12);
    let t_close_rep = 1.0 - t_ext_rep;

    // Column `j` (`1..=m`) corresponds to haplotype index `j - 1`:
    let in_rep = |j: usize| -> bool { j >= 1 && (j - 1) >= tr.r_lo && (j - 1) < tr.r_hi };
    let t_open_at = |j: usize| -> f64 {
        if in_rep(j) {
            delta_rep
        } else {
            t_open_base
        }
    };
    let t_stay_at = |j: usize| -> f64 { 1.0 - 2.0 * t_open_at(j) };
    let t_ext_at = |j: usize| -> f64 {
        if in_rep(j) {
            t_ext_rep
        } else {
            t_ext_base
        }
    };
    let t_close_at = |j: usize| -> f64 {
        if in_rep(j) {
            t_close_rep
        } else {
            t_close_base
        }
    };

    let lut = lin_lut();
    let max_col = (f0 + n + band + 2).min(m);
    let min_col = (f0 + 1).saturating_sub(band).max(1);
    let span_cols = max_col - min_col + 2;

    let mut m_prev = vec![0.0_f64; span_cols];
    let mut i_prev = vec![0.0_f64; span_cols];
    let mut m_cur = vec![0.0_f64; span_cols];
    let mut i_cur = vec![0.0_f64; span_cols];
    let mut d_row = vec![0.0_f64; span_cols];
    let mut o_prev = 0.0_f64;
    let mut scale_shifts: i32 = 0;

    let pe0 = &lut[qualities[0] as usize];
    m_prev[(f0 + 1) - min_col + 1] = emit_lin(query[0], haplotype[f0], pe0);

    for row_i in 1..n {
        let base = query[row_i];
        let pe = &lut[qualities[row_i] as usize];
        let p_ins_ar = if row_i >= tr.period {
            let prev_b = query[row_i - tr.period];
            let p_phred = emit_lin(base, prev_b, pe);
            (1.0 - params.zeta_ar) * p_phred + 0.25 * params.zeta_ar
        } else {
            0.25
        };

        let center = f0 + row_i + 1;
        let j_lo = center.saturating_sub(band).max(min_col);
        let j_hi = (center + band).min(max_col);
        let prev_lo = (center - 1).saturating_sub(band).max(min_col);
        let prev_hi = (center - 1 + band).min(max_col);

        for k in (j_lo - min_col + 1)..=(j_hi - min_col + 1) {
            m_cur[k] = 0.0;
            i_cur[k] = 0.0;
            d_row[k] = 0.0;
        }

        let d_lo = j_lo.max(2);
        for j in d_lo..=j_hi {
            let kj = j - min_col + 1;
            let prev_m = if j > prev_lo && j - 1 <= prev_hi {
                m_prev[kj - 1]
            } else {
                0.0
            };
            let prev_d = if j > d_lo { d_row[kj - 1] } else { 0.0 };
            d_row[kj] = prev_m * t_open_at(j - 1) + prev_d * t_ext_at(j - 1);
        }

        let mut pre_o = o_prev;
        if j_hi == m && m >= prev_lo && m <= prev_hi {
            let km = m - min_col + 1;
            pre_o += m_prev[km] * (t_stay_at(m) + t_open_at(m)) + i_prev[km] * t_close_at(m);
        }
        if j_hi == m {
            let km = m - min_col + 1;
            pre_o += d_row[km];
        }
        let mut o_cur = pre_o * 0.25;
        let mut row_max = o_cur;

        for j in j_lo..=j_hi {
            let kj = j - min_col + 1;
            let pm_j = if j >= prev_lo && j <= prev_hi {
                m_prev[kj]
            } else {
                0.0
            };
            let pi_j = if j >= prev_lo && j <= prev_hi {
                i_prev[kj]
            } else {
                0.0
            };
            let p_ins = if in_rep(j) { p_ins_ar } else { 0.25 };
            let ic = (pm_j * t_open_at(j) + pi_j * t_ext_at(j)) * p_ins;
            i_cur[kj] = ic;
            if ic > row_max {
                row_max = ic;
            }
            if j >= 2 {
                let pm_jm1 = if j > prev_lo && j - 1 <= prev_hi {
                    m_prev[kj - 1]
                } else {
                    0.0
                };
                let pi_jm1 = if j > prev_lo && j - 1 <= prev_hi {
                    i_prev[kj - 1]
                } else {
                    0.0
                };
                let pd_jm1 = if j > d_lo { d_row[kj - 1] } else { 0.0 };
                let pre_m = pm_jm1 * t_stay_at(j - 1)
                    + pi_jm1 * t_close_at(j - 1)
                    + pd_jm1 * t_close_at(j - 1);
                if pre_m > 0.0 {
                    let mc = pre_m * emit_lin(base, haplotype[j - 1], pe);
                    m_cur[kj] = mc;
                    if mc > row_max {
                        row_max = mc;
                    }
                }
            }
        }

        if row_max > 0.0 && row_max < DOWN_SCALE_THRESH {
            for k in (j_lo - min_col + 1)..=(j_hi - min_col + 1) {
                m_cur[k] *= UP_SCALE_FACTOR;
                i_cur[k] *= UP_SCALE_FACTOR;
            }
            o_cur *= UP_SCALE_FACTOR;
            scale_shifts -= 1;
        }

        std::mem::swap(&mut m_prev, &mut m_cur);
        std::mem::swap(&mut i_prev, &mut i_cur);
        o_prev = o_cur;
    }

    let last_center = f0 + n;
    let last_lo = last_center.saturating_sub(band).max(min_col);
    let last_hi = (last_center + band).min(max_col);
    let mut total = o_prev;
    for j in last_lo..=last_hi {
        let kj = j - min_col + 1;
        total += m_prev[kj] + i_prev[kj];
    }
    if total <= 0.0 {
        f64::NEG_INFINITY
    } else {
        total.ln() + (scale_shifts as f64) * LN_2_TIMES_512
    }
}

// ============================================================================
// Unified Stage 8 Target & Decoy Pair Scorer (`8D.1`, `8D.2`, `8D.3` Combinations)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Stage8TargetEval {
    pub score: f64,
    pub best_w_shift: usize,
    pub delta_focal: usize,
}

fn collect_top_5p_starts(
    query: &[u8],
    qual: &[u8],
    seq: &[u8],
    max_starts: usize,
) -> (f64, Vec<usize>) {
    let m = seq.len();
    if m == 0 || query.is_empty() {
        return (f64::NEG_INFINITY, Vec::new());
    }
    let (best_v, spans) = free_end_viterbi_spans_localized_fast(query, qual, seq, 0, m);
    if !best_v.is_finite() || spans.is_empty() {
        return (f64::NEG_INFINITY, Vec::new());
    }
    // Keep only genuinely competitive 5' starts (`>= best_v - 6.5` nats, `e^-6.5 = 0.0015`):
    let thresh = best_v - 6.5;
    let mut best_by_start: BTreeMap<usize, f64> = BTreeMap::new();
    for &(sv, s0_min, s0_max, _) in &spans {
        if sv >= thresh {
            for s0 in [s0_min, s0_max] {
                if s0 < m {
                    let e = best_by_start.entry(s0).or_insert(f64::NEG_INFINITY);
                    if sv > *e {
                        *e = sv;
                    }
                }
            }
        }
    }
    let mut ranked: Vec<(usize, f64)> = best_by_start.into_iter().collect();
    ranked.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let mut chosen: Vec<usize> = Vec::with_capacity(max_starts);
    for &(s0, _) in ranked.iter().take(max_starts) {
        if !chosen.contains(&s0) {
            chosen.push(s0);
        }
    }
    chosen.sort_unstable();
    (best_v, chosen)
}

/// Evaluates `(q_fwd, qual_fwd, q_rev, qual_rev)` on target haplotype `hap_cur` (paired with `hap_other`
/// at shared envelope `[e0, e1_cur)` vs `[e0, e1_other)`) under `cfg`.
pub fn score_target_haplotype_stage8(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    hap_cur: &[u8],
    hap_other: &[u8],
    e0: usize,
    e1_cur: usize,
    e1_other: usize,
    cfg: &Stage8EngineConfig,
) -> Stage8TargetEval {
    let m = hap_cur.len();
    let delta = e1_cur.abs_diff(e1_other);
    if m < MIN_SPAN {
        return Stage8TargetEval {
            score: f64::NEG_INFINITY,
            best_w_shift: 0,
            delta_focal: delta,
        };
    }

    let tract_opt = if cfg.enable_8d3_repeat_hmm {
        detect_focal_repeat_tract(hap_cur, hap_other, e0, e1_cur, e1_other)
    } else {
        None
    };

    // Case A: Band-Slice Quotient Forward Pair-HMM (`8D.2` and/or `8D.3`, with optional `8D.1` `psi_sym`):
    if cfg.enable_8d2_forward_quot || cfg.enable_8d3_repeat_hmm {
        let hap_rc = revcomp_local(hap_cur);
        let q_rev_5p = revcomp_local(q_rev);
        let mut qual_rev_5p = qual_rev.to_vec();
        qual_rev_5p.reverse();

        let tract_rc = tract_opt.map(|t| DetectedRepeatTract {
            period: t.period,
            r_lo: m.saturating_sub(t.r_hi),
            r_hi: m.saturating_sub(t.r_lo),
            shared_l_eff: t.shared_l_eff,
        });

        let (_, starts_f) = collect_top_5p_starts(q_fwd, qual_fwd, hap_cur, MAX_CANDIDATE_STARTS);
        let (_, starts_rc) =
            collect_top_5p_starts(&q_rev_5p, &qual_rev_5p, &hap_rc, MAX_CANDIDATE_STARTS);
        if starts_f.is_empty() || starts_rc.is_empty() {
            return Stage8TargetEval {
                score: f64::NEG_INFINITY,
                best_w_shift: 0,
                delta_focal: delta,
            };
        }

        // Group `starts_f` and `starts_rc` into band-slice equivalence classes keyed by `H[s0 .. (s0 + n).min(m)]`:
        let nf = q_fwd.len();
        let nr = q_rev_5p.len();
        let mut classes_f: BTreeMap<&[u8], (f64, Vec<usize>)> = BTreeMap::new();
        for s0 in starts_f {
            let sc = if cfg.enable_8d3_repeat_hmm {
                forward_5p_anchored_repeat_ar_banded(
                    q_fwd,
                    qual_fwd,
                    hap_cur,
                    s0,
                    FORWARD_BAND,
                    tract_opt,
                    &cfg.repeat_params,
                )
            } else {
                forward_5p_anchored_2p512_banded(q_fwd, qual_fwd, hap_cur, s0, FORWARD_BAND)
            };
            let key = &hap_cur[s0..(s0 + nf).min(m)];
            let entry = classes_f
                .entry(key)
                .or_insert_with(|| (f64::NEG_INFINITY, Vec::new()));
            if sc > entry.0 {
                entry.0 = sc;
            }
            entry.1.push(s0);
        }

        let mut classes_r: BTreeMap<&[u8], (f64, Vec<usize>)> = BTreeMap::new();
        for s0_rc in starts_rc {
            let sc = if cfg.enable_8d3_repeat_hmm {
                forward_5p_anchored_repeat_ar_banded(
                    &q_rev_5p,
                    &qual_rev_5p,
                    &hap_rc,
                    s0_rc,
                    FORWARD_BAND,
                    tract_rc,
                    &cfg.repeat_params,
                )
            } else {
                forward_5p_anchored_2p512_banded(
                    &q_rev_5p,
                    &qual_rev_5p,
                    &hap_rc,
                    s0_rc,
                    FORWARD_BAND,
                )
            };
            let r1 = m - s0_rc;
            let key = &hap_rc[s0_rc..(s0_rc + nr).min(m)];
            let entry = classes_r
                .entry(key)
                .or_insert_with(|| (f64::NEG_INFINITY, Vec::new()));
            if sc > entry.0 {
                entry.0 = sc;
            }
            entry.1.push(r1);
        }

        let mut terms: Vec<f64> = Vec::with_capacity(classes_f.len() * classes_r.len());
        let mut best_term = f64::NEG_INFINITY;
        let mut best_w = 0_usize;

        for (ff, f0_list) in classes_f.values() {
            if !ff.is_finite() {
                continue;
            }
            for (fr, r1_list) in classes_r.values() {
                if !fr.is_finite() {
                    continue;
                }
                let mut best_psi = f64::NEG_INFINITY;
                let mut w_for_pair = 0_usize;
                for &f0 in f0_list {
                    for &r1 in r1_list {
                        if r1 >= f0 + MIN_SPAN && (r1 - f0) <= MAX_SPAN {
                            let (eq_sh, w, d) =
                                canonical_short_equiv_span(f0, r1, e0, e1_cur, e1_other);
                            let psi = if cfg.enable_8d1_sym_frag {
                                cfg.sym_frag_kde
                                    .as_ref()
                                    .map_or(0.0, |kde| kde.psi_from_eq_short(eq_sh, d))
                            } else {
                                0.0
                            };
                            if psi > best_psi {
                                best_psi = psi;
                                w_for_pair = w;
                            }
                        }
                    }
                }
                if best_psi.is_finite() {
                    let t_val = *ff + *fr + best_psi;
                    if t_val > best_term {
                        best_term = t_val;
                        best_w = w_for_pair;
                    }
                    if cfg.enable_8d2_forward_quot {
                        terms.push(t_val);
                    }
                }
            }
        }
        let final_sc = if cfg.enable_8d2_forward_quot {
            logsumexp_slice(&terms)
        } else {
            best_term
        };
        return Stage8TargetEval {
            score: final_sc,
            best_w_shift: best_w,
            delta_focal: delta,
        };
    }

    // Case B: Pure `8D.1` (`enable_8d1_sym_frag == true`, Viterbi multi-endpoint placement + `psi_sym`):
    let (_, fs) = free_end_viterbi_spans_localized_fast(q_fwd, qual_fwd, hap_cur, 0, m);
    let (_, rs) = free_end_viterbi_spans_localized_fast(q_rev, qual_rev, hap_cur, 0, m);
    let mut best_sc = f64::NEG_INFINITY;
    let mut best_w = 0_usize;
    for &(sf, f0, _, f1) in &fs {
        for &(sr, _, r0, r1) in &rs {
            if f1 <= r1 && f0 <= r0 && (MIN_SPAN..=MAX_SPAN).contains(&(r1 - f0)) {
                let (eq_sh, w, d) = canonical_short_equiv_span(f0, r1, e0, e1_cur, e1_other);
                let psi = cfg
                    .sym_frag_kde
                    .as_ref()
                    .map_or(0.0, |kde| kde.psi_from_eq_short(eq_sh, d));
                let tot = sf + sr + psi;
                if tot > best_sc {
                    best_sc = tot;
                    best_w = w;
                }
            }
        }
    }
    Stage8TargetEval {
        score: best_sc,
        best_w_shift: best_w,
        delta_focal: delta,
    }
}

/// Evaluates a single-direction decoy window `decoy` using the **exact same** probability measure
/// (`8D.1`, `8D.2`, `8D.3`) as `score_target_haplotype_stage8`, guaranteeing `margin == 0.0` (`0`-ULP)
/// whenever `decoy` contains an identical sequence copy (`V5`).
pub fn score_decoy_unidir_stage8(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    decoy: &[u8],
    w_shift: usize,
    delta_focal: usize,
    shared_l_eff_opt: Option<(usize, usize)>, // `(period, shared_l_eff)` when `8D.3` is active
    cutoff: f64,
    cfg: &Stage8EngineConfig,
) -> f64 {
    let m = decoy.len();
    if m < MIN_SPAN {
        return f64::NEG_INFINITY;
    }
    let ln_025 = -1.386_294_361_119_890_6_f64;
    let ln_100 = 4.605_170_185_988_092_f64;
    let ed_f = myers_semiglobal_min_edits(q_fwd, decoy);
    let ub_f = stage8_mate_upper_bound(qual_fwd, ed_f, cfg);
    if cutoff.is_finite() && ub_f - (q_fwd.len() as f64) * ln_025 < ln_100 - 1.0e-9 {
        return f64::NEG_INFINITY;
    }
    let ed_r = myers_semiglobal_min_edits(q_rev, decoy);
    let ub_r = stage8_mate_upper_bound(qual_rev, ed_r, cfg);
    if cutoff.is_finite()
        && (ub_r - (q_rev.len() as f64) * ln_025 < ln_100 - 1.0e-9 || ub_f + ub_r < cutoff - 1.0e-9)
    {
        return f64::NEG_INFINITY;
    }

    if cfg.enable_8d2_forward_quot || cfg.enable_8d3_repeat_hmm {
        let (_best_vf, mut starts_f) =
            collect_top_5p_starts(q_fwd, qual_fwd, decoy, MAX_CANDIDATE_STARTS);
        augment_with_myers_5p_starts(q_fwd, decoy, 6, &mut starts_f);
        if starts_f.is_empty() {
            return f64::NEG_INFINITY;
        }
        let dec_rc = revcomp_local(decoy);
        let q_rev_5p = revcomp_local(q_rev);
        let mut qual_rev_5p = qual_rev.to_vec();
        qual_rev_5p.reverse();
        let (_best_vr, mut starts_rc) =
            collect_top_5p_starts(&q_rev_5p, &qual_rev_5p, &dec_rc, MAX_CANDIDATE_STARTS);
        augment_with_myers_5p_starts(&q_rev_5p, &dec_rc, 6, &mut starts_rc);
        if starts_rc.is_empty() {
            return f64::NEG_INFINITY;
        }

        // Detect matching period-`P` repeat tract inside `decoy` near `starts_f[0]` if `8D.3` is active:
        let tract_dec =
            if let (true, Some((p_t, l_eff_t))) = (cfg.enable_8d3_repeat_hmm, shared_l_eff_opt) {
                find_repeat_tract_in_decoy(decoy, starts_f[0], q_fwd.len() + MAX_SPAN, p_t, l_eff_t)
            } else {
                None
            };
        let tract_dec_rc = tract_dec.map(|t| DetectedRepeatTract {
            period: t.period,
            r_lo: m.saturating_sub(t.r_hi),
            r_hi: m.saturating_sub(t.r_lo),
            shared_l_eff: t.shared_l_eff,
        });

        let nf = q_fwd.len();
        let nr = q_rev_5p.len();
        let mut classes_f: BTreeMap<&[u8], (f64, Vec<usize>)> = BTreeMap::new();
        for s0 in starts_f {
            let sc = if cfg.enable_8d3_repeat_hmm {
                forward_5p_anchored_repeat_ar_banded(
                    q_fwd,
                    qual_fwd,
                    decoy,
                    s0,
                    FORWARD_BAND,
                    tract_dec,
                    &cfg.repeat_params,
                )
            } else {
                forward_5p_anchored_2p512_banded(q_fwd, qual_fwd, decoy, s0, FORWARD_BAND)
            };
            let key = &decoy[s0..(s0 + nf).min(m)];
            let entry = classes_f
                .entry(key)
                .or_insert_with(|| (f64::NEG_INFINITY, Vec::new()));
            if sc > entry.0 {
                entry.0 = sc;
            }
            entry.1.push(s0);
        }

        let mut classes_r: BTreeMap<&[u8], (f64, Vec<usize>)> = BTreeMap::new();
        for s0_rc in starts_rc {
            let sc = if cfg.enable_8d3_repeat_hmm {
                forward_5p_anchored_repeat_ar_banded(
                    &q_rev_5p,
                    &qual_rev_5p,
                    &dec_rc,
                    s0_rc,
                    FORWARD_BAND,
                    tract_dec_rc,
                    &cfg.repeat_params,
                )
            } else {
                forward_5p_anchored_2p512_banded(
                    &q_rev_5p,
                    &qual_rev_5p,
                    &dec_rc,
                    s0_rc,
                    FORWARD_BAND,
                )
            };
            let r1 = m - s0_rc;
            let key = &dec_rc[s0_rc..(s0_rc + nr).min(m)];
            let entry = classes_r
                .entry(key)
                .or_insert_with(|| (f64::NEG_INFINITY, Vec::new()));
            if sc > entry.0 {
                entry.0 = sc;
            }
            entry.1.push(r1);
        }

        let mut terms: Vec<f64> = Vec::with_capacity(classes_f.len() * classes_r.len());
        let mut best_term = f64::NEG_INFINITY;
        for (ff, f0_list) in classes_f.values() {
            if !ff.is_finite() {
                continue;
            }
            for (fr, r1_list) in classes_r.values() {
                if !fr.is_finite() {
                    continue;
                }
                let mut best_psi = f64::NEG_INFINITY;
                for &f0 in f0_list {
                    for &r1 in r1_list {
                        if r1 >= f0 + MIN_SPAN && (r1 - f0) <= MAX_SPAN {
                            let eq_sh = (r1 - f0).saturating_sub(w_shift).max(MIN_SPAN);
                            let psi = if cfg.enable_8d1_sym_frag {
                                cfg.sym_frag_kde
                                    .as_ref()
                                    .map_or(0.0, |kde| kde.psi_from_eq_short(eq_sh, delta_focal))
                            } else {
                                0.0
                            };
                            if psi > best_psi {
                                best_psi = psi;
                            }
                        }
                    }
                }
                if best_psi.is_finite() {
                    let tv = *ff + *fr + best_psi;
                    if tv > best_term {
                        best_term = tv;
                    }
                    if cfg.enable_8d2_forward_quot {
                        terms.push(tv);
                    }
                }
            }
        }
        return if cfg.enable_8d2_forward_quot {
            logsumexp_slice(&terms)
        } else {
            best_term
        };
    }

    // Pure `8D.1` on decoy (with single-mate Viterbi pruning before running Mate 2):
    let (best_vf, fs) = free_end_viterbi_spans_localized_fast(q_fwd, qual_fwd, decoy, 0, m);
    if fs.is_empty() || (cutoff.is_finite() && best_vf + ub_r < cutoff - 1.0e-9) {
        return f64::NEG_INFINITY;
    }
    let (_, rs) = free_end_viterbi_spans_localized_fast(q_rev, qual_rev, decoy, 0, m);
    let mut best_sc = f64::NEG_INFINITY;
    for &(sf, f0, _, f1) in &fs {
        for &(sr, _, r0, r1) in &rs {
            if f1 <= r1 && f0 <= r0 && (MIN_SPAN..=MAX_SPAN).contains(&(r1 - f0)) {
                let eq_sh = (r1 - f0).saturating_sub(w_shift).max(MIN_SPAN);
                let psi = cfg
                    .sym_frag_kde
                    .as_ref()
                    .map_or(0.0, |kde| kde.psi_from_eq_short(eq_sh, delta_focal));
                let tot = sf + sr + psi;
                if tot > best_sc {
                    best_sc = tot;
                }
            }
        }
    }
    best_sc
}

pub fn score_decoy_bidir_stage8(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    decoy: &[u8],
    w_shift: usize,
    delta_focal: usize,
    shared_l_eff_opt: Option<(usize, usize)>,
    cutoff: f64,
    cfg: &Stage8EngineConfig,
) -> f64 {
    let s_plus = score_decoy_unidir_stage8(
        q_fwd,
        qual_fwd,
        q_rev,
        qual_rev,
        decoy,
        w_shift,
        delta_focal,
        shared_l_eff_opt,
        cutoff,
        cfg,
    );
    let eff_cut = cutoff.max(s_plus);
    let q_rev_rc = revcomp_local(q_rev);
    let mut qual_rev_rc = qual_rev.to_vec();
    qual_rev_rc.reverse();
    let q_fwd_rc = revcomp_local(q_fwd);
    let mut qual_fwd_rc = qual_fwd.to_vec();
    qual_fwd_rc.reverse();
    let s_minus = score_decoy_unidir_stage8(
        &q_rev_rc,
        &qual_rev_rc,
        &q_fwd_rc,
        &qual_fwd_rc,
        decoy,
        w_shift,
        delta_focal,
        shared_l_eff_opt,
        eff_cut,
        cfg,
    );
    s_plus.max(s_minus)
}

fn find_repeat_tract_in_decoy(
    decoy: &[u8],
    approx_lo: usize,
    span_len: usize,
    period: usize,
    shared_l_eff: usize,
) -> Option<DetectedRepeatTract> {
    let hi_lim = (approx_lo + span_len).min(decoy.len());
    let mut best: Option<(usize, usize)> = None;
    let mut i = approx_lo.saturating_sub(16);
    while i + period <= hi_lim {
        let motif = &decoy[i..i + period];
        if motif
            .iter()
            .all(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
        {
            let mut j = i + period;
            while j < decoy.len() && decoy[j].eq_ignore_ascii_case(&motif[(j - i) % period]) {
                j += 1;
            }
            if j - i >= (2 * period).max(6) && best.is_none_or(|b| (j - i) > (b.1 - b.0)) {
                best = Some((i, j));
            }
            i += 1;
        } else {
            i += 1;
        }
    }
    best.map(|(r_lo, r_hi)| DetectedRepeatTract {
        period,
        r_lo,
        r_hi,
        shared_l_eff,
    })
}

// ============================================================================
// 8E.1: Hierarchical Phase Prior (`--emit-haplotype-inferred`)
// ============================================================================

/// Computes the `8E.1` hierarchical phase-weighted log-odds `(slot1 vs slot0)` for `--emit-haplotype-inferred`:
/// - Enforces `eps_flip >= max(0.02, phase_flip_floor)` (`|prior LLR| <= ln 49 = 3.892 < ln 100` for ALL `K`),
/// - Requires strict non-zero direct focal-indel discrimination (`max_b |s_{1,b} - s_{0,b}| > 1e-6`) so
///   pure flank/cis-SNP-only reads NEVER emit inferred focal indel calls (`CE2` / `CE4`).
pub fn compute_haplotype_inferred_log_odds_8e1(
    sites: &[MultiVariantSite],
    focal_idx: usize,
    bg_pairs: &[CompressedBackgroundPair],
    pair_scores: &[(f64, f64)],
    phase_flip_floor: f64,
) -> (Option<u8>, f64) {
    let mut max_direct_diff = 0.0_f64;
    for &(s0, s1) in pair_scores {
        if s0.is_finite() && s1.is_finite() {
            let d = (s1 - s0).abs();
            if d > max_direct_diff {
                max_direct_diff = d;
            }
        }
    }
    // Mandatory direct focal-indel tie-breaker (`0` pure cis-SNP-only calls):
    if max_direct_diff <= 1.0e-6 {
        return (None, 0.0);
    }

    let focal = &sites[focal_idx];
    let eps_flip = match focal.phase_set {
        None => 0.50,
        Some(fps) => {
            let mut min_dist = usize::MAX;
            for (i, s) in sites.iter().enumerate() {
                if i != focal_idx
                    && !s.is_held_out_truth_marker
                    && s.is_heterozygous_in_donor()
                    && s.phase_set == Some(fps)
                {
                    let d = s.pos0.abs_diff(focal.pos0);
                    if d < min_dist {
                        min_dist = d;
                    }
                }
            }
            if min_dist == usize::MAX {
                0.50
            } else {
                (phase_flip_floor.max(0.02) + (min_dist as f64) * 1.0e-4).clamp(0.02, 0.50)
            }
        }
    };

    let mut m0 = f64::NEG_INFINITY;
    let mut m1 = f64::NEG_INFINITY;
    for &(s0, s1) in pair_scores {
        if s0 > m0 {
            m0 = s0;
        }
        if s1 > m1 {
            m1 = s1;
        }
    }
    if !m0.is_finite() || !m1.is_finite() {
        return (None, 0.0);
    }

    let mut sum0 = 0.0_f64;
    let mut sum1 = 0.0_f64;
    for (p, &(s0, s1)) in bg_pairs.iter().zip(pair_scores.iter()) {
        let w0 = (p.bio_mult_0 as f64) * (1.0 - eps_flip) + (p.nonbio_mult_0 as f64) * eps_flip;
        let w1 = (p.bio_mult_1 as f64) * (1.0 - eps_flip) + (p.nonbio_mult_1 as f64) * eps_flip;
        if w0 > 0.0 && s0.is_finite() {
            sum0 += w0 * (s0 - m0).exp();
        }
        if w1 > 0.0 && s1.is_finite() {
            sum1 += w1 * (s1 - m1).exp();
        }
    }
    if sum0 <= 0.0 || sum1 <= 0.0 {
        return (None, 0.0);
    }
    let l0 = m0 + sum0.ln();
    let l1 = m1 + sum1.ln();
    let lo = l1 - l0;
    let ln_100 = 4.605_170_185_988_092;
    let slot = if lo >= ln_100 {
        Some(1_u8)
    } else if lo <= -ln_100 {
        Some(0_u8)
    } else {
        None
    };
    (slot, lo)
}

/// Repeat-aware & `psi_sym`-weighted inward FR placement helper (`best_fr_placement_stage8`):
/// When `8D.1`, `8D.2`, or `8D.3` is active, resolves repeat-tied endpoints (`f0_min != f0_max` or
/// `r0_min != r0_max` or multiple tied repeat copies) using `psi_sym(L | a, Delta)` instead of
/// discarding `f0_min != f0_max` fail-closed.
pub fn best_fr_placement_stage8(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    src_hap: &[u8],
    e0: usize,
    e1_src: usize,
    e1_opp: usize,
    max_read_indel_bp: usize,
    cfg: &Stage8EngineConfig,
) -> Option<(f64, usize, usize, usize, usize)> {
    let m = src_hap.len();
    let (_, f_spans) = free_end_viterbi_spans_localized_fast(q_fwd, qual_fwd, src_hap, 0, m);
    let (_, r_spans) = free_end_viterbi_spans_localized_fast(q_rev, qual_rev, src_hap, 0, m);
    let mut best: Option<(f64, bool, usize, usize, usize, usize)> = None;

    for &(sf, f0_min, f0_max, f1) in &f_spans {
        let f0_cands: [usize; 2] = [f0_min, f0_max];
        let n_fc = if f0_min == f0_max { 1 } else { 2 };
        for &f0 in &f0_cands[..n_fc] {
            if f1 <= f0 || (f1 - f0).abs_diff(q_fwd.len()) > max_read_indel_bp {
                continue;
            }
            for &(sr, r0_min, r0_max, r1) in &r_spans {
                if f1 > r1 {
                    continue;
                }
                let r0_cands: [usize; 2] = [r0_min, r0_max];
                let n_rc = if r0_min == r0_max { 1 } else { 2 };
                for &r0 in &r0_cands[..n_rc] {
                    if r1 <= r0 || f0 > r0 || (r1 - r0).abs_diff(q_rev.len()) > max_read_indel_bp {
                        continue;
                    }
                    let span = r1 - f0;
                    if !(MIN_SPAN..=MAX_SPAN).contains(&span) {
                        continue;
                    }
                    let psi = if cfg.enable_8d1_sym_frag {
                        let (eq_sh, _, d) = canonical_short_equiv_span(f0, r1, e0, e1_src, e1_opp);
                        cfg.sym_frag_kde
                            .as_ref()
                            .map_or(0.0, |kde| kde.psi_from_eq_short(eq_sh, d))
                    } else {
                        0.0
                    };
                    let tot = sf + sr + psi;
                    let has_outer_flank = f0 <= e0 || r1 >= e1_src;
                    let better = match best {
                        None => true,
                        Some((b_sc, b_fl, _, _, _, _)) => {
                            if (tot - b_sc).abs() > 1.0e-12 {
                                tot > b_sc
                            } else {
                                has_outer_flank && !b_fl
                            }
                        }
                    };
                    if better {
                        best = Some((tot, has_outer_flank, f0, f1, r0, r1));
                    }
                }
            }
        }
    }
    best.map(|(sc, _, f0, f1, r0, r1)| (sc, f0, f1, r0, r1))
}

#[pyfunction]
#[pyo3(signature = (isizes, sigma0=7.5, beta=0.03))]
pub fn fit_shrunk_empirical_isize_log_pmf_py(
    isizes: Vec<usize>,
    sigma0: f64,
    beta: f64,
) -> Vec<f64> {
    fit_shrunk_empirical_isize_log_pmf(&isizes, sigma0, beta).to_vec()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_8d1_kde_sums_to_one_and_sym_frag_is_zero_ulp_unbiased_on_homologous_shift() {
        let obs: Vec<usize> = (60..=320).cycle().take(5000).collect();
        let lp = fit_shrunk_empirical_isize_log_pmf(&obs, 7.5, 0.03);
        let sum_p: f64 = lp[MIN_SPAN..=KDE_MAX_L].iter().map(|&v| v.exp()).sum();
        assert!((sum_p - 1.0).abs() <= 1.0e-12, "KDE sum={sum_p}");

        let kde = SymFragKdeTable::from_log_pmf(&lp).expect("valid kde");
        // Enclosing fragment on 14-bp insertion (`e0=100`, `e1_ref=101`, `e1_alt=115`):
        let (eq_ref, _, d_ref) = canonical_short_equiv_span(60, 210, 100, 101, 115);
        let (eq_alt, _, d_alt) = canonical_short_equiv_span(60, 224, 100, 115, 101);
        assert_eq!(eq_ref, eq_alt);
        assert_eq!(d_ref, d_alt);
        assert_eq!(
            kde.psi_from_eq_short(eq_ref, d_ref),
            kde.psi_from_eq_short(eq_alt, d_alt)
        );
    }

    #[test]
    fn test_8d3_autoregressive_repeat_forward_sums_to_one_exact() {
        let hap = b"ACGTCACACACACACACACATGCA";
        let tract = Some(DetectedRepeatTract {
            period: 2,
            r_lo: 4,
            r_hi: 20,
            shared_l_eff: 16,
        });
        let rp = RepeatHmmParams::default();
        let bases = *b"ACGT";
        let quals = [25_u8, 30, 22, 35, 28];
        let mut sum_p = 0.0_f64;
        for mask in 0..(1_usize << 10) {
            let q = [
                bases[mask & 3],
                bases[(mask >> 2) & 3],
                bases[(mask >> 4) & 3],
                bases[(mask >> 6) & 3],
                bases[(mask >> 8) & 3],
            ];
            let lp = forward_5p_anchored_repeat_ar_banded(&q, &quals, hap, 4, 28, tract, &rp);
            sum_p += lp.exp();
        }
        assert!(
            (sum_p - 1.0).abs() <= 1.0e-12,
            "8D.3 AR Repeat Forward sum-to-one violated: {sum_p}"
        );
    }

    #[test]
    fn test_8d2_band_slice_quotient_eliminates_repeat_copy_multiplicity_paradox() {
        let mut h0 = b"ACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
        h0.extend_from_slice(&b"CA".repeat(30)); // 60 bp
        h0.extend_from_slice(b"TGCATGCATGCATGCATGCATGCA");

        let mut h1 = b"ACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
        h1.extend_from_slice(&b"CA".repeat(40)); // 80 bp
        h1.extend_from_slice(b"TGCATGCATGCATGCATGCATGCA");

        // Dual repeat-interior pair `(CA)_18` (`36 bp` mates): ZERO flank information!
        let q_fwd = b"CA".repeat(18);
        let q_rev = b"CA".repeat(18);
        let qual = vec![35_u8; 36];
        let cfg = Stage8EngineConfig {
            enable_8d2_forward_quot: true,
            ..Default::default()
        };
        let s0 = score_target_haplotype_stage8(
            &q_fwd, &qual, &q_rev, &qual, &h0, &h1, 32, 92, 112, &cfg,
        );
        let s1 = score_target_haplotype_stage8(
            &q_fwd, &qual, &q_rev, &qual, &h1, &h0, 32, 112, 92, &cfg,
        );
        assert!(
            (s1.score - s0.score).abs() < 0.05,
            "Repeat multiplicity paradox leaked: s1={} vs s0={}",
            s1.score,
            s0.score
        );
    }

    #[test]
    fn test_8e1_hierarchical_phase_prior_bounded_below_ln100_on_zero_or_tiny_direct_evidence() {
        let sites = vec![
            MultiVariantSite {
                pos0: 100,
                alleles: vec![b"A".to_vec(), b"ACGTACGT".to_vec()],
                donor_gt: [0, 1],
                phase_set: Some(1),
                is_held_out_truth_marker: false,
            },
            MultiVariantSite {
                pos0: 140,
                alleles: vec![b"C".to_vec(), b"T".to_vec()],
                donor_gt: [0, 1],
                phase_set: Some(1),
                is_held_out_truth_marker: false,
            },
        ];
        let bg_pairs = vec![
            CompressedBackgroundPair {
                active_bg_id: 0,
                is_bio_slot0: true,
                is_bio_slot1: false,
                bio_mult_0: 4,
                nonbio_mult_0: 0,
                bio_mult_1: 0,
                nonbio_mult_1: 4,
                multiplicity: 4,
                seq_slot0: Vec::new(),
                seq_slot1: Vec::new(),
            },
            CompressedBackgroundPair {
                active_bg_id: 1,
                is_bio_slot0: false,
                is_bio_slot1: true,
                bio_mult_0: 0,
                nonbio_mult_0: 4,
                bio_mult_1: 4,
                nonbio_mult_1: 0,
                multiplicity: 4,
                seq_slot0: Vec::new(),
                seq_slot1: Vec::new(),
            },
        ];
        // Pure cis-SNP-only (`s0 == s1` on every background, huge 40-nat cis-SNP match on bg 1):
        let (slot_zero, lo_zero) = compute_haplotype_inferred_log_odds_8e1(
            &sites,
            0,
            &bg_pairs,
            &[(-45.0, -45.0), (-5.0, -5.0)],
            0.02,
        );
        assert_eq!(slot_zero, None);
        assert_eq!(lo_zero, 0.0);

        // Tiny `0.1` nat noise + 40-nat cis-SNP: bounded by `ln(49) + 0.1 = 3.99 < ln(100) = 4.605`:
        let (slot_tiny, lo_tiny) = compute_haplotype_inferred_log_odds_8e1(
            &sites,
            0,
            &bg_pairs,
            &[(-45.0, -44.9), (-5.0, -4.9)],
            0.02,
        );
        assert_eq!(slot_tiny, None);
        assert!(lo_tiny < 4.605_170_185_988_092);
    }

    #[test]
    fn test_v2_and_v5_symmetry_and_padded_decoy_zero_margin_across_all_stage8_ablations() {
        let obs: Vec<usize> = (80..=320).cycle().take(4000).collect();
        let lp = fit_shrunk_empirical_isize_log_pmf(&obs, 7.5, 0.03);
        let kde = SymFragKdeTable::from_log_pmf(&lp).unwrap();

        let mut h_ref = b"TGACTGACTGACTGACTGACTGACTGACTGACTGACTGAC".to_vec(); // 40 bp
        h_ref.extend_from_slice(&b"CA".repeat(6)); // 12 bp repeat
        h_ref.extend_from_slice(b"GTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCA"); // 40 bp -> 92 bp total

        let mut h_alt = b"TGACTGACTGACTGACTGACTGACTGACTGACTGACTGAC".to_vec();
        h_alt.extend_from_slice(&b"CA".repeat(12)); // 24 bp repeat (+12 bp ins)
        h_alt.extend_from_slice(b"GTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCA"); // 104 bp total

        // Enclosing ALT pair `[10..58)` and `[52..100)` (`span = 90` on ALT, `eq_sh = 78`):
        let q_f = h_alt[10..58].to_vec();
        let q_r = h_alt[52..100].to_vec();
        let qual = vec![32_u8; 48];

        // Padded genomic decoy containing `h_alt` flanked by 120 bp on BOTH sides:
        let mut padded_decoy = b"CCGTAACC".repeat(15); // 120 bp
        padded_decoy.extend_from_slice(&h_alt);
        padded_decoy.extend_from_slice(&b"TTAGGCCT".repeat(15)); // 120 bp

        for (en_d1, en_d2, en_d3) in [
            (true, false, false),
            (false, true, false),
            (false, false, true),
            (true, true, true),
        ] {
            let cfg = Stage8EngineConfig {
                enable_8d1_sym_frag: en_d1,
                sym_frag_kde: Some(kde.clone()),
                enable_8d2_forward_quot: en_d2,
                enable_8e1_haplotype_inferred: false,
                phase_flip_floor: 0.02,
                enable_8d3_repeat_hmm: en_d3,
                repeat_params: RepeatHmmParams::default(),
                ..Default::default()
            };

            let s_alt = score_target_haplotype_stage8(
                &q_f, &qual, &q_r, &qual, &h_alt, &h_ref, 40, 64, 52, &cfg,
            );
            let s_ref = score_target_haplotype_stage8(
                &q_f, &qual, &q_r, &qual, &h_ref, &h_alt, 40, 52, 64, &cfg,
            );
            let llr_fwd = s_alt.score - s_ref.score;
            assert!(llr_fwd > 8.0, "expected strong ALT LLR, got {llr_fwd}");

            // V2a: swap(REF, ALT) exact negation:
            let s_new_ref = score_target_haplotype_stage8(
                &q_f, &qual, &q_r, &qual, &h_alt, &h_ref, 40, 64, 52, &cfg,
            );
            let s_new_alt = score_target_haplotype_stage8(
                &q_f, &qual, &q_r, &qual, &h_ref, &h_alt, 40, 52, 64, &cfg,
            );
            assert_eq!(s_new_alt.score - s_new_ref.score, -llr_fwd);

            // V2b: revcomp(H_REF, H_ALT) + swapped mates invariance:
            let h_ref_rc = revcomp_local(&h_ref);
            let h_alt_rc = revcomp_local(&h_alt);
            let q_f_rc_pair = revcomp_local(&q_r);
            let q_r_rc_pair = revcomp_local(&q_f);
            let s_alt_rc = score_target_haplotype_stage8(
                &q_f_rc_pair,
                &qual,
                &q_r_rc_pair,
                &qual,
                &h_alt_rc,
                &h_ref_rc,
                40,
                64,
                52,
                &cfg,
            );
            let s_ref_rc = score_target_haplotype_stage8(
                &q_f_rc_pair,
                &qual,
                &q_r_rc_pair,
                &qual,
                &h_ref_rc,
                &h_alt_rc,
                40,
                52,
                64,
                &cfg,
            );
            assert!(
                ((s_alt_rc.score - s_ref_rc.score) - llr_fwd).abs() <= 1.0e-11,
                "revcomp asymmetry under ({en_d1},{en_d2},{en_d3}): {} vs {}",
                s_alt_rc.score - s_ref_rc.score,
                llr_fwd
            );

            // V5: Identical sequence embedded in +120 bp padded genomic decoy window -> margin == 0.0!
            let tr_opt = detect_focal_repeat_tract(&h_alt, &h_ref, 40, 64, 52)
                .map(|t| (t.period, t.shared_l_eff));
            let s_dec = score_decoy_bidir_stage8(
                &q_f,
                &qual,
                &q_r,
                &qual,
                &padded_decoy,
                s_alt.best_w_shift,
                s_alt.delta_focal,
                tr_opt,
                s_alt.score - 5.0,
                &cfg,
            );
            assert!(
                (s_alt.score - s_dec).abs() <= 1.0e-11,
                "V5 padded decoy margin non-zero under ({en_d1},{en_d2},{en_d3}): target={} vs decoy={}",
                s_alt.score,
                s_dec
            );
        }
    }
}
