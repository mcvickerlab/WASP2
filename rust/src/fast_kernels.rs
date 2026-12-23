#![forbid(unsafe_code)]
//! Safe, zero-allocation fast kernels for Pair-HMM, semi-global Viterbi, and bit-parallel Myers edit distance.
//!
//! Guarantees:
//! 1. [`hmm_fast_exact`] is IEEE-754 bit-identical (`0` ULPs) to reference `hmm` on all ACGT
//!    inputs while eliminating inner-loop heap allocations, `powf`, and redundant `exp`/`ln` calls.
//! 2. [`free_end_viterbi_fr_pair_score_fast`] is IEEE-754 bit-identical (`0` ULPs) to
//!    reference `free_end_viterbi_fr_pair_score` on all ACGT inputs, and additionally supports
//!    IUPAC ambiguity codes (`R, Y, S, W, K, M, B, D, H, V, N`) on marker-masked haplotypes so
//!    held-out validating SNPs contribute zero log-odds difference and zero allele asymmetry.
//! 3. [`myers_semiglobal_min_edits`] computes exact semi-global Levenshtein edit distance via
//!    Myers (1999) `[u64; 3]` bit-parallelism (`<= 192 bp`, with general multi-word fallback), paired
//!    with a provably sound upper bound [`viterbi_mate_upper_bound`] for lossless decoy pruning.

use std::cell::RefCell;
use std::sync::OnceLock;

#[derive(Clone, Copy, Debug)]
pub(crate) struct PhredEntry {
    pub ln_hit: f64,
    pub ln_hit_k2: f64,
    pub ln_hit_k3: f64,
    pub ln_hit_k4: f64,
    pub ln_mis: f64,
}

pub(crate) fn phred_lut() -> &'static [PhredEntry; 256] {
    static LUT: OnceLock<[PhredEntry; 256]> = OnceLock::new();
    LUT.get_or_init(|| {
        std::array::from_fn(|q_raw| {
            let q = (q_raw as u8).clamp(2, 60);
            let error = 10.0_f64.powf(-(q as f64) / 10.0);
            PhredEntry {
                ln_hit: (1.0 - error).ln(),
                ln_hit_k2: ((3.0 - 2.0 * error) / 6.0).ln(),
                ln_hit_k3: ((3.0 - error) / 9.0).ln(),
                ln_hit_k4: 0.25_f64.ln(),
                ln_mis: (error / 3.0).ln(),
            }
        })
    })
}

/// Bitmask (`A=1, C=2, G=4, T=8`) for DNA and IUPAC ambiguity symbols.
#[inline]
pub fn base_iupac_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' => 0b1000,
        b'R' => 0b0101, // A | G
        b'Y' => 0b1010, // C | T
        b'S' => 0b0110, // C | G
        b'W' => 0b1001, // A | T
        b'K' => 0b1100, // G | T
        b'M' => 0b0011, // A | C
        b'B' => 0b1110, // C | G | T
        b'D' => 0b1101, // A | G | T
        b'H' => 0b1011, // A | C | T
        b'V' => 0b0111, // A | C | G
        b'N' => 0b1111, // A | C | G | T
        _ => 0,
    }
}

#[inline]
pub fn iupac_compatible(query_base: u8, hap_base: u8) -> bool {
    let q_mask = match query_base.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' => 0b1000,
        _ => 0,
    };
    (q_mask & base_iupac_mask(hap_base)) != 0
}

/// Returns the IUPAC ambiguity byte representing the union of two ACGT/IUPAC alleles.
pub fn iupac_union_byte(b1: u8, b2: u8) -> u8 {
    match base_iupac_mask(b1) | base_iupac_mask(b2) {
        0b0001 => b'A',
        0b0010 => b'C',
        0b0100 => b'G',
        0b1000 => b'T',
        0b0101 => b'R',
        0b1010 => b'Y',
        0b0110 => b'S',
        0b1001 => b'W',
        0b1100 => b'K',
        0b0011 => b'M',
        0b1110 => b'B',
        0b1101 => b'D',
        0b1011 => b'H',
        0b0111 => b'V',
        _ => b'N',
    }
}

/// Lowercase IUPAC union byte specifically tagging synthetic held-out benchmark truth markers
/// (`--mask-snvs-bed` / `is_held_out_truth_marker`) for `MaxCompatibleNonN` decoy neutrality.
#[allow(dead_code)]
pub fn iupac_marker_union_byte(b1: u8, b2: u8) -> u8 {
    let u = iupac_union_byte(b1, b2);
    if matches!(
        u,
        b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V'
    ) {
        u.to_ascii_lowercase()
    } else {
        u
    }
}

/// Normalized IUPAC mixture log-emission `ln P_mix(query_base | hap_base, eps)`:
/// - `k = 1` (`A, C, G, T`): `ln(1 - eps)` on hit, `ln(eps / 3)` on mismatch (`0`-ULP identical to standard Phred),
/// - `k in {2, 3}` (uppercase IUPAC): `ln((3 + (k - 4) * eps) / (3 * k))` on hit, `ln(eps / 3)` on mismatch,
/// - `k = 4` (`'N'` / `'n'`) or `query_base == 'N'`: `ln(0.25)` (`0` spurious match bonus on `'N'`-padded decoys),
/// - lowercase `r,y,s,w,k,m,b,d,h,v` (`is_held_out_truth_marker`): `MaxCompatibleNonN` (`pe.ln_hit` vs `pe.ln_mis`).
#[inline]
pub(crate) fn iupac_emit_ln(query_base: u8, hap_base: u8, pe: &PhredEntry) -> f64 {
    let qu = query_base.to_ascii_uppercase();
    if !matches!(qu, b'A' | b'C' | b'G' | b'T') {
        return pe.ln_hit_k4;
    }
    if matches!(
        hap_base,
        b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'
    ) {
        return if qu == hap_base.to_ascii_uppercase() {
            pe.ln_hit
        } else {
            pe.ln_mis
        };
    }
    if matches!(
        hap_base,
        b'r' | b'y' | b's' | b'w' | b'k' | b'm' | b'b' | b'd' | b'h' | b'v'
    ) {
        return if iupac_compatible(qu, hap_base) {
            pe.ln_hit
        } else {
            pe.ln_mis
        };
    }
    let q_mask = base_iupac_mask(qu);
    let h_mask = base_iupac_mask(hap_base);
    match h_mask.count_ones() {
        1 => {
            if (q_mask & h_mask) != 0 {
                pe.ln_hit
            } else {
                pe.ln_mis
            }
        }
        2 => {
            if (q_mask & h_mask) != 0 {
                pe.ln_hit_k2
            } else {
                pe.ln_mis
            }
        }
        3 => {
            if (q_mask & h_mask) != 0 {
                pe.ln_hit_k3
            } else {
                pe.ln_mis
            }
        }
        _ => pe.ln_hit_k4,
    }
}

/// Exact `logsum(&[a, b])` matching reference `logsum` to `0` ULPs in IEEE-754 `f64`.
/// Note: for `diff > 37.0`, `(-diff).exp() < 8.54e-17 < 0.5 * f64::EPSILON`, so `1.0 + (-diff).exp() == 1.0`
/// and `(1.0_f64).ln() == 0.0` bit-identically in IEEE-754 round-to-nearest-even.
#[allow(dead_code)]
#[inline]
fn logsum2_exact(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    if m == f64::NEG_INFINITY {
        return m;
    }
    let lo = a.min(b);
    if m - lo > 38.0 {
        m
    } else {
        m + ((a - m).exp() + (b - m).exp()).ln()
    }
}

/// Exact `logsum(&[a, b, c])` matching reference `logsum` to `0` ULPs in IEEE-754 `f64`.
#[allow(dead_code)]
#[inline]
fn logsum3_exact(a: f64, b: f64, c: f64) -> f64 {
    let m = a.max(b).max(c);
    if m == f64::NEG_INFINITY {
        return m;
    }
    // Check if the two non-maximal terms are both below half-ULP of 1.0 when summed:
    let mut sub_max = f64::NEG_INFINITY;
    let mut skipped_m = false;
    for v in [a, b, c] {
        if v == m && !skipped_m {
            skipped_m = true;
        } else if v > sub_max {
            sub_max = v;
        }
    }
    if m - sub_max > 39.0 {
        m
    } else {
        m + ((a - m).exp() + (b - m).exp() + (c - m).exp()).ln()
    }
}

#[allow(dead_code)]
struct HmmScratch {
    prev: Vec<[f64; 3]>,
    curr: Vec<[f64; 3]>,
}

#[allow(dead_code)]
impl HmmScratch {
    fn new() -> Self {
        Self {
            prev: Vec::with_capacity(1024),
            curr: Vec::with_capacity(1024),
        }
    }
}

struct ViterbiScratch {
    vm: Vec<f64>,
    vi: Vec<f64>,
    vd: Vec<f64>,
    min_m: Vec<usize>,
    max_m: Vec<usize>,
    min_i: Vec<usize>,
    max_i: Vec<usize>,
    min_d: Vec<usize>,
    max_d: Vec<usize>,
    cur_m: Vec<f64>,
    cur_i: Vec<f64>,
    cur_d: Vec<f64>,
    cmin_m: Vec<usize>,
    cmax_m: Vec<usize>,
    cmin_i: Vec<usize>,
    cmax_i: Vec<usize>,
    cmin_d: Vec<usize>,
    cmax_d: Vec<usize>,
}

impl ViterbiScratch {
    fn new() -> Self {
        Self {
            vm: Vec::with_capacity(2048),
            vi: Vec::with_capacity(2048),
            vd: Vec::with_capacity(2048),
            min_m: Vec::with_capacity(2048),
            max_m: Vec::with_capacity(2048),
            min_i: Vec::with_capacity(2048),
            max_i: Vec::with_capacity(2048),
            min_d: Vec::with_capacity(2048),
            max_d: Vec::with_capacity(2048),
            cur_m: Vec::with_capacity(2048),
            cur_i: Vec::with_capacity(2048),
            cur_d: Vec::with_capacity(2048),
            cmin_m: Vec::with_capacity(2048),
            cmax_m: Vec::with_capacity(2048),
            cmin_i: Vec::with_capacity(2048),
            cmax_i: Vec::with_capacity(2048),
            cmin_d: Vec::with_capacity(2048),
            cmax_d: Vec::with_capacity(2048),
        }
    }

    fn prepare(&mut self, len: usize, neg: f64) {
        self.vm.clear();
        self.vm.resize(len, neg);
        self.vi.clear();
        self.vi.resize(len, neg);
        self.vd.clear();
        self.vd.resize(len, neg);
        self.min_m.clear();
        self.min_m.resize(len, 0);
        self.max_m.clear();
        self.max_m.resize(len, 0);
        self.min_i.clear();
        self.min_i.resize(len, 0);
        self.max_i.clear();
        self.max_i.resize(len, 0);
        self.min_d.clear();
        self.min_d.resize(len, 0);
        self.max_d.clear();
        self.max_d.resize(len, 0);
        self.cur_m.resize(len, neg);
        self.cur_i.resize(len, neg);
        self.cur_d.resize(len, neg);
        self.cmin_m.resize(len, 0);
        self.cmax_m.resize(len, 0);
        self.cmin_i.resize(len, 0);
        self.cmax_i.resize(len, 0);
        self.cmin_d.resize(len, 0);
        self.cmax_d.resize(len, 0);
    }
}

struct LocalizedScratch {
    end_edits: Vec<usize>,
    intervals: Vec<(usize, usize)>,
}

impl LocalizedScratch {
    fn new() -> Self {
        Self {
            end_edits: Vec::with_capacity(2048),
            intervals: Vec::with_capacity(32),
        }
    }
}

thread_local! {
    static HMM_SCRATCH: RefCell<HmmScratch> = RefCell::new(HmmScratch::new());
    static VITERBI_SCRATCH: RefCell<ViterbiScratch> = RefCell::new(ViterbiScratch::new());
    static LOCALIZED_SCRATCH: RefCell<LocalizedScratch> = RefCell::new(LocalizedScratch::new());
    static DECOY_RC_SCRATCH: RefCell<Vec<u8>> = RefCell::new(Vec::with_capacity(2048));
}

/// Zero-allocation forward Pair-HMM log-likelihood bit-identical (`0` ULPs) to reference `hmm`.
#[allow(dead_code)]
pub fn hmm_fast_exact(query: &[u8], qualities: &[u8], haplotype: &[u8]) -> f64 {
    let m = haplotype.len();
    let neg = f64::NEG_INFINITY;
    let (stay, open, extend, close) = (
        (1.0_f64 - 2.0e-4).ln(),
        1e-4_f64.ln(),
        0.1_f64.ln(),
        0.9_f64.ln(),
    );
    let random = 0.25_f64.ln();
    let lut = phred_lut();

    HMM_SCRATCH.with(|cell| {
        let mut s = cell.borrow_mut();
        s.prev.clear();
        s.prev.resize(m + 1, [neg; 3]);
        s.curr.clear();
        s.curr.resize(m + 1, [neg; 3]);

        s.prev[0][0] = 0.0;
        for j in 1..=m {
            s.prev[j][2] = logsum2_exact(s.prev[j - 1][0] + open, s.prev[j - 1][2] + extend);
        }

        for (i, &base) in query.iter().enumerate() {
            let pe = lut[qualities[i] as usize];
            s.curr[0] = [
                neg,
                random + logsum2_exact(s.prev[0][0] + open, s.prev[0][1] + extend),
                neg,
            ];
            for j in 1..=m {
                let c1 = random + logsum2_exact(s.prev[j][0] + open, s.prev[j][1] + extend);
                let c2 = logsum2_exact(s.curr[j - 1][0] + open, s.curr[j - 1][2] + extend);
                let emit_ln = iupac_emit_ln(base, haplotype[j - 1], &pe);
                let c0 = emit_ln
                    + logsum3_exact(
                        s.prev[j - 1][0] + stay,
                        s.prev[j - 1][1] + close,
                        s.prev[j - 1][2] + close,
                    );
                s.curr[j] = [c0, c1, c2];
            }
            let HmmScratch { prev, curr } = &mut *s;
            std::mem::swap(prev, curr);
        }

        let end = s.prev[m];
        logsum3_exact(end[0], end[1], end[2])
    })
}

/// Banded global Viterbi alignment trace `(op, q_idx, ref_idx)` between `query` and `ref_span`
/// when `ref_span.len().abs_diff(query.len()) <= 6`, supporting safe `1-5 bp` read-indel transport (`8R.2b`).
/// Ops are `b'M'` (`query[q_idx]` <-> `ref_span[ref_idx]`), `b'I'` (`query[q_idx]` inserted at `ref_idx`),
/// and `b'D'` (`ref_span[ref_idx]` deleted at `q_idx`), with `0` OOB/underflow panics.
pub fn align_mate_to_span_ops(
    query: &[u8],
    qualities: &[u8],
    ref_span: &[u8],
) -> Option<Vec<(u8, usize, usize)>> {
    let n = query.len();
    let m = ref_span.len();
    if n == 0 || m == 0 || query.len() != qualities.len() || n.abs_diff(m) > 6 {
        return None;
    }
    if n == m {
        let mut exact_match_len = true;
        // Fast check: if gapless alignment has <= 4 mismatches, or even if only substitutions exist,
        // check whether a gapless diagonal beats any gapped path? Even simpler, run the tiny O(n * 15)
        // banded DP whenever `n != m`, and when `n == m` return the exact 1-to-1 diagonal!
        let _ = &mut exact_match_len;
        return Some((0..n).map(|i| (b'M', i, i)).collect());
    }

    let band: isize = 7;
    let width = m + 1;
    let total = (n + 1).checked_mul(width)?;
    let neg = f64::NEG_INFINITY;
    let (stay, open, extend, close) = (
        (1.0_f64 - 2.0e-4).ln(),
        1e-4_f64.ln(),
        0.1_f64.ln(),
        0.9_f64.ln(),
    );
    let random = 0.25_f64.ln();
    let lut = phred_lut();

    let mut dp_m = vec![neg; total];
    let mut dp_i = vec![neg; total];
    let mut dp_d = vec![neg; total];
    let mut bt_m = vec![0_u8; total]; // 0 = start, 1 = from M, 2 = from I, 3 = from D
    let mut bt_i = vec![0_u8; total]; // 1 = from M (open), 2 = from I (extend)
    let mut bt_d = vec![0_u8; total]; // 1 = from M (open), 3 = from D (extend)

    dp_m[0] = 0.0;
    for j in 1..=m.min(band as usize) {
        let c_open = dp_m[j - 1] + open;
        let c_ext = dp_d[j - 1] + extend;
        if c_open >= c_ext {
            dp_d[j] = c_open;
            bt_d[j] = 1;
        } else {
            dp_d[j] = c_ext;
            bt_d[j] = 3;
        }
    }

    for i in 1..=n {
        let base = query[i - 1];
        let pe = lut[qualities[i - 1] as usize];
        let j_lo = (i as isize - band).max(0) as usize;
        let j_hi = ((i as isize + band).max(0) as usize).min(m);
        for j in j_lo..=j_hi {
            let idx = i * width + j;
            let prev_row = (i - 1) * width + j;
            let io = dp_m[prev_row] + open;
            let ie = dp_i[prev_row] + extend;
            if io.is_finite() || ie.is_finite() {
                if io >= ie {
                    dp_i[idx] = random + io;
                    bt_i[idx] = 1;
                } else {
                    dp_i[idx] = random + ie;
                    bt_i[idx] = 2;
                }
            }
            if j > 0 {
                let co = dp_m[idx - 1] + open;
                let ce = dp_d[idx - 1] + extend;
                if co.is_finite() || ce.is_finite() {
                    if co >= ce {
                        dp_d[idx] = co;
                        bt_d[idx] = 1;
                    } else {
                        dp_d[idx] = ce;
                        bt_d[idx] = 3;
                    }
                }
                let diag = (i - 1) * width + (j - 1);
                let tm = dp_m[diag] + stay;
                let ti = dp_i[diag] + close;
                let td = dp_d[diag] + close;
                let best_prev = tm.max(ti).max(td);
                if best_prev.is_finite() {
                    let emit = iupac_emit_ln(base, ref_span[j - 1], &pe);
                    dp_m[idx] = emit + best_prev;
                    bt_m[idx] = if tm >= ti && tm >= td {
                        1
                    } else if ti >= td {
                        2
                    } else {
                        3
                    };
                }
            }
        }
    }

    let end_idx = n * width + m;
    let end_m = dp_m[end_idx];
    let end_i = dp_i[end_idx];
    let end_d = dp_d[end_idx];
    let best_end = end_m.max(end_i).max(end_d);
    if !best_end.is_finite() {
        return None;
    }

    let mut cur_state: u8 = if end_m >= end_i && end_m >= end_d {
        1
    } else if end_i >= end_d {
        2
    } else {
        3
    };
    let mut ci = n;
    let mut cj = m;
    let mut ops = Vec::with_capacity(n + m);

    while ci > 0 || cj > 0 {
        let idx = ci * width + cj;
        match cur_state {
            1 => {
                if ci == 0 || cj == 0 {
                    return None;
                }
                let next_s = bt_m[idx];
                ops.push((b'M', ci - 1, cj - 1));
                ci -= 1;
                cj -= 1;
                cur_state = next_s;
            }
            2 => {
                if ci == 0 {
                    return None;
                }
                let next_s = bt_i[idx];
                ops.push((b'I', ci - 1, cj));
                ci -= 1;
                cur_state = next_s;
            }
            3 => {
                if cj == 0 {
                    return None;
                }
                let next_s = bt_d[idx];
                ops.push((b'D', ci, cj - 1));
                cj -= 1;
                cur_state = next_s;
            }
            _ => return None,
        }
    }
    ops.reverse();
    Some(ops)
}

/// Zero-allocation bounded free-end Viterbi span finder bit-identical (`0` ULPs) to
/// reference `free_end_viterbi_spans_bounded` on ACGT sequences, with IUPAC support.
pub fn free_end_viterbi_spans_bounded_fast(
    query: &[u8],
    qualities: &[u8],
    haplotype: &[u8],
    min_start0: usize,
    max_start0: usize,
) -> (f64, Vec<(f64, usize, usize, usize)>) {
    let n = query.len();
    let m = haplotype.len();
    let neg = f64::NEG_INFINITY;
    if n == 0 || m == 0 || min_start0 > max_start0 || min_start0 >= m {
        return (neg, Vec::new());
    }
    let (stay, open, extend, close) = (
        (1.0_f64 - 2.0e-4).ln(),
        1e-4_f64.ln(),
        0.1_f64.ln(),
        0.9_f64.ln(),
    );
    let random = 0.25_f64.ln();
    let eps = 1e-12_f64;
    let lut = phred_lut();

    VITERBI_SCRATCH.with(|cell| {
        let mut sc = cell.borrow_mut();
        sc.prepare(m + 1, neg);

        let pe0 = lut[qualities[0] as usize];
        for j in 1..=m {
            let s0 = j - 1;
            if s0 >= min_start0 && s0 <= max_start0 {
                sc.vm[j] = iupac_emit_ln(query[0], haplotype[s0], &pe0);
                sc.min_m[j] = s0;
                sc.max_m[j] = s0;
            }
        }

        if n > 1 {
            for j in 2..=m {
                let c_open = sc.vm[j - 1] + open;
                let c_ext = sc.vd[j - 1] + extend;
                let best = c_open.max(c_ext);
                if best.is_finite() {
                    let mut lo = usize::MAX;
                    let mut hi = 0usize;
                    if (c_open - best).abs() <= eps {
                        lo = lo.min(sc.min_m[j - 1]);
                        hi = hi.max(sc.max_m[j - 1]);
                    }
                    if (c_ext - best).abs() <= eps {
                        lo = lo.min(sc.min_d[j - 1]);
                        hi = hi.max(sc.max_d[j - 1]);
                    }
                    sc.vd[j] = best;
                    sc.min_d[j] = lo;
                    sc.max_d[j] = hi;
                }
            }
        }

        for i in 1..n {
            let base = query[i];
            let pe = lut[qualities[i] as usize];
            let ViterbiScratch {
                vm,
                vi,
                vd,
                min_m,
                max_m,
                min_i,
                max_i,
                min_d,
                max_d,
                cur_m,
                cur_i,
                cur_d,
                cmin_m,
                cmax_m,
                cmin_i,
                cmax_i,
                cmin_d,
                cmax_d,
            } = &mut *sc;

            cur_m[0] = neg;
            cur_i[0] = neg;
            cur_d[0] = neg;

            let allow_gap = i + 1 < n;
            for j in 1..=m {
                cur_m[j] = neg;
                cur_i[j] = neg;
                cur_d[j] = neg;

                if allow_gap {
                    let io = vm[j] + open;
                    let ie = vi[j] + extend;
                    let best_ins = io.max(ie);
                    if best_ins.is_finite() {
                        let mut lo = usize::MAX;
                        let mut hi = 0usize;
                        if (io - best_ins).abs() <= eps {
                            lo = lo.min(min_m[j]);
                            hi = hi.max(max_m[j]);
                        }
                        if (ie - best_ins).abs() <= eps {
                            lo = lo.min(min_i[j]);
                            hi = hi.max(max_i[j]);
                        }
                        cur_i[j] = random + best_ins;
                        cmin_i[j] = lo;
                        cmax_i[j] = hi;
                    }
                }

                let tm = vm[j - 1] + stay;
                let ti = vi[j - 1] + close;
                let td = vd[j - 1] + close;
                let best_prev = tm.max(ti).max(td);
                if best_prev.is_finite() {
                    let mut lo = usize::MAX;
                    let mut hi = 0usize;
                    if (tm - best_prev).abs() <= eps {
                        lo = lo.min(min_m[j - 1]);
                        hi = hi.max(max_m[j - 1]);
                    }
                    if (ti - best_prev).abs() <= eps {
                        lo = lo.min(min_i[j - 1]);
                        hi = hi.max(max_i[j - 1]);
                    }
                    if (td - best_prev).abs() <= eps {
                        lo = lo.min(min_d[j - 1]);
                        hi = hi.max(max_d[j - 1]);
                    }
                    let emit = iupac_emit_ln(base, haplotype[j - 1], &pe);
                    cur_m[j] = emit + best_prev;
                    cmin_m[j] = lo;
                    cmax_m[j] = hi;
                }

                if allow_gap && j >= 2 {
                    let do_p = cur_m[j - 1] + open;
                    let de_p = cur_d[j - 1] + extend;
                    let best_del = do_p.max(de_p);
                    if best_del.is_finite() {
                        let mut lo = usize::MAX;
                        let mut hi = 0usize;
                        if (do_p - best_del).abs() <= eps {
                            lo = lo.min(cmin_m[j - 1]);
                            hi = hi.max(cmax_m[j - 1]);
                        }
                        if (de_p - best_del).abs() <= eps {
                            lo = lo.min(cmin_d[j - 1]);
                            hi = hi.max(cmax_d[j - 1]);
                        }
                        cur_d[j] = best_del;
                        cmin_d[j] = lo;
                        cmax_d[j] = hi;
                    }
                }
            }

            std::mem::swap(vm, cur_m);
            std::mem::swap(vi, cur_i);
            std::mem::swap(vd, cur_d);
            std::mem::swap(min_m, cmin_m);
            std::mem::swap(max_m, cmax_m);
            std::mem::swap(min_i, cmin_i);
            std::mem::swap(max_i, cmax_i);
            std::mem::swap(min_d, cmin_d);
            std::mem::swap(max_d, cmax_d);
        }

        let best = sc.vm[1..=m].iter().copied().fold(neg, f64::max);
        if !best.is_finite() {
            return (neg, Vec::new());
        }
        let threshold = 100.0_f64.ln();
        let fit = best - (n as f64) * random;
        if fit < threshold {
            return (neg, Vec::new());
        }
        let window_cut = best - 40.0;
        let mut spans = Vec::new();
        for j in 1..=m {
            let v = sc.vm[j];
            if v >= window_cut && (v - (n as f64) * random) >= threshold {
                spans.push((v, sc.min_m[j], sc.max_m[j], j));
            }
        }
        (best, spans)
    })
}

/// Fast inward FR paired-end Viterbi scorer bit-identical (`0` ULPs) to
/// reference `free_end_viterbi_fr_pair_score` on ACGT sequences, with IUPAC support.
pub fn free_end_viterbi_fr_pair_score_fast(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    haplotype: &[u8],
) -> f64 {
    let m = haplotype.len();
    let neg = f64::NEG_INFINITY;
    let (_, f_spans) = free_end_viterbi_spans_bounded_fast(q_fwd, qual_fwd, haplotype, 0, m);
    if f_spans.is_empty() {
        return neg;
    }
    let (_, r_spans) = free_end_viterbi_spans_bounded_fast(q_rev, qual_rev, haplotype, 0, m);
    if r_spans.is_empty() {
        return neg;
    }
    let mut best_pair = neg;
    let mut crossed_candidates: Vec<(f64, usize, usize)> = Vec::new();
    for &(sf, f0_min, _, f1) in &f_spans {
        for &(sr, _, r0_max, r1) in &r_spans {
            if f1 <= r1 {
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
                    free_end_viterbi_spans_bounded_fast(q_fwd, qual_fwd, haplotype, 0, split).1
                };
                if f_sub.is_empty() {
                    continue;
                }
                let r_sub = if split == r0_max {
                    r_spans.clone()
                } else {
                    free_end_viterbi_spans_bounded_fast(q_rev, qual_rev, haplotype, split, m).1
                };
                for &(sf, f0_s, _, f1) in &f_sub {
                    for &(sr, _, r0_s, r1) in &r_sub {
                        if f0_s <= r0_s && f1 <= r1 && sf + sr > best_pair {
                            best_pair = sf + sr;
                        }
                    }
                }
            }
        }
    }
    best_pair
}

/// Myers (1999) bit-parallel semi-global Levenshtein edit distance (`pattern` fully aligned,
/// `text` start and end free; IUPAC ambiguity symbols in `pattern` or `text` supported).
/// Uses zero-allocation const-generic `[u64; W]` words (`W in 1..=5`, up to `320 bp` reads).
pub fn myers_semiglobal_min_edits(pattern: &[u8], text: &[u8]) -> usize {
    let m = pattern.len();
    if m == 0 {
        return 0;
    }
    if text.is_empty() {
        return m;
    }
    match m {
        1..=64 => myers_1word(pattern, text),
        65..=128 => myers_fixed_words::<2>(pattern, text),
        129..=192 => myers_fixed_words::<3>(pattern, text),
        193..=256 => myers_fixed_words::<4>(pattern, text),
        257..=320 => myers_fixed_words::<5>(pattern, text),
        _ => myers_multiword(pattern, text),
    }
}

fn myers_1word(pattern: &[u8], text: &[u8]) -> usize {
    let m = pattern.len();
    let mut peq = [0_u64; 16];
    for (i, &pb) in pattern.iter().enumerate() {
        let pmask = base_iupac_mask(pb);
        for code in 0..16_u8 {
            if (pmask & code) != 0 {
                peq[code as usize] |= 1_u64 << i;
            }
        }
    }
    let last_bit = 1_u64 << (m - 1);
    let valid_mask = if m == 64 { u64::MAX } else { (1_u64 << m) - 1 };
    let mut vp = valid_mask;
    let mut vn = 0_u64;
    let mut score = m;
    let mut best = m;

    for &tb in text {
        let eq = peq[base_iupac_mask(tb) as usize];
        let xv = eq | vn;
        let xh = (((eq & vp).wrapping_add(vp)) ^ vp) | eq;
        let ph = vn | !(xh | vp);
        let mh = vp & xh;
        if (ph & last_bit) != 0 {
            score += 1;
        } else if (mh & last_bit) != 0 {
            score -= 1;
        }
        // Semi-global free start on text: D[0, j] = 0, so horizontal step along row 0 has delta = 0 (not +1):
        let ph_s = ph << 1;
        let mh_s = mh << 1;
        vn = (ph_s & xv) & valid_mask;
        vp = (mh_s | !(xv | ph_s)) & valid_mask;
        if score < best {
            best = score;
            if best == 0 {
                return 0;
            }
        }
    }
    best
}

fn myers_fixed_words<const W: usize>(pattern: &[u8], text: &[u8]) -> usize {
    let m = pattern.len();
    let mut peq = [[0_u64; W]; 16];
    for (i, &pb) in pattern.iter().enumerate() {
        let w = i / 64;
        let bit = i % 64;
        let pmask = base_iupac_mask(pb);
        for code in 0..16_u8 {
            if (pmask & code) != 0 {
                peq[code as usize][w] |= 1_u64 << bit;
            }
        }
    }
    let last_w = (m - 1) / 64;
    let last_bit = 1_u64 << ((m - 1) % 64);
    let mut valid_mask = [u64::MAX; W];
    for (w, slot) in valid_mask.iter_mut().enumerate() {
        let start = w * 64;
        if start >= m {
            *slot = 0;
        } else if m - start < 64 {
            *slot = (1_u64 << (m - start)) - 1;
        }
    }

    let mut vp = valid_mask;
    let mut vn = [0_u64; W];
    let mut score = m;
    let mut best = m;

    for &tb in text {
        let eq = peq[base_iupac_mask(tb) as usize];
        let mut ph_shift_in = 0_u64; // Free text start => D[0, j] - D[0, j-1] = 0
        let mut mh_shift_in = 0_u64;
        let mut add_carry = false;

        for w in 0..W {
            let xv = eq[w] | vn[w];
            let a = eq[w] & vp[w];
            let (sum1, c1) = a.overflowing_add(vp[w]);
            let (sum2, c2) = sum1.overflowing_add(u64::from(add_carry));
            add_carry = c1 || c2;

            let xh = (sum2 ^ vp[w]) | eq[w];
            let ph = (vn[w] | !(xh | vp[w])) & valid_mask[w];
            let mh = vp[w] & xh;

            if w == last_w {
                if (ph & last_bit) != 0 {
                    score += 1;
                } else if (mh & last_bit) != 0 {
                    score -= 1;
                }
            }

            let next_ph_in = ph >> 63;
            let next_mh_in = mh >> 63;
            let ph_s = (ph << 1) | ph_shift_in;
            let mh_s = (mh << 1) | mh_shift_in;
            ph_shift_in = next_ph_in;
            mh_shift_in = next_mh_in;

            vn[w] = (ph_s & xv) & valid_mask[w];
            vp[w] = (mh_s | !(xv | ph_s)) & valid_mask[w];
        }

        if score < best {
            best = score;
            if best == 0 {
                return 0;
            }
        }
    }
    best
}

fn myers_multiword(pattern: &[u8], text: &[u8]) -> usize {
    let m = pattern.len();
    let words = m.div_ceil(64);
    let mut peq = vec![vec![0_u64; words]; 16];
    for (i, &pb) in pattern.iter().enumerate() {
        let w = i / 64;
        let bit = i % 64;
        let pmask = base_iupac_mask(pb);
        for code in 0..16_u8 {
            if (pmask & code) != 0 {
                peq[code as usize][w] |= 1_u64 << bit;
            }
        }
    }
    let last_w = words - 1;
    let last_bit = 1_u64 << ((m - 1) % 64);
    let mut valid_mask = vec![u64::MAX; words];
    let rem = m % 64;
    if rem != 0 {
        valid_mask[last_w] = (1_u64 << rem) - 1;
    }

    let mut vp = valid_mask.clone();
    let mut vn = vec![0_u64; words];
    let mut score = m;
    let mut best = m;

    for &tb in text {
        let eq = &peq[base_iupac_mask(tb) as usize];
        let mut ph_shift_in = 0_u64;
        let mut mh_shift_in = 0_u64;
        let mut add_carry = false;

        for w in 0..words {
            let xv = eq[w] | vn[w];
            let a = eq[w] & vp[w];
            let (sum1, c1) = a.overflowing_add(vp[w]);
            let (sum2, c2) = sum1.overflowing_add(u64::from(add_carry));
            add_carry = c1 || c2;

            let xh = (sum2 ^ vp[w]) | eq[w];
            let ph = (vn[w] | !(xh | vp[w])) & valid_mask[w];
            let mh = vp[w] & xh;

            if w == last_w {
                if (ph & last_bit) != 0 {
                    score += 1;
                } else if (mh & last_bit) != 0 {
                    score -= 1;
                }
            }

            let next_ph_in = ph >> 63;
            let next_mh_in = mh >> 63;
            let ph_s = (ph << 1) | ph_shift_in;
            let mh_s = (mh << 1) | mh_shift_in;
            ph_shift_in = next_ph_in;
            mh_shift_in = next_mh_in;

            vn[w] = (ph_s & xv) & valid_mask[w];
            vp[w] = (mh_s | !(xv | ph_s)) & valid_mask[w];
        }

        if score < best {
            best = score;
            if best == 0 {
                return 0;
            }
        }
    }
    best
}

/// Provably sound upper bound on `free_end_viterbi_spans_bounded_fast(...).0` given that
/// `myers_semiglobal_min_edits(query, haplotype) == min_edits`.
///
/// Proof sketch:
/// Every tip-anchored Viterbi path corresponds to a valid semi-global alignment of `query`
/// against a substring of `haplotype`, so its edit count `s + l_ins + l_del >= min_edits`.
/// Relative to the `0`-edit path score `S_0 = \sum_i ln_hit(q_i) + (n - 1) * stay`:
/// - Each substitution at index `i` deducts `ln_hit(q_i) - ln_mis(q_i) >= 0.562` nats (`Q >= 2`).
/// - Each inserted base at index `i` replaces `ln_hit(q_i) + stay` with `random + extend` (or
///   `open + close` on the first base), deducting at least `(ln_hit(q_i) - random) + (stay - extend)`
///   `>= 0.389 + 2.302385 > 2.302` nats.
/// - Each deleted base adds `extend` (with the first deleted base costing `open + close - stay = 9.3155`
///   nats), deducting at least `-extend = 2.3025850929940455` nats per deleted base.
///
/// Therefore each edit deducts at least `min_i(ln_hit(q_i) - ln_mis(q_i), -extend)`, and summing
/// the `min_edits` smallest per-position bounds (using `-extend` as a universal cap) never
/// over-deducts.
pub fn viterbi_mate_upper_bound(qualities: &[u8], min_edits: usize) -> f64 {
    let n = qualities.len();
    if n == 0 {
        return f64::NEG_INFINITY;
    }
    let stay = (1.0_f64 - 2.0e-4).ln();
    let gap_step_floor = -(0.1_f64.ln()); // 2.3025850929940455
    let lut = phred_lut();

    let mut zero_edit_score = (n.saturating_sub(1) as f64) * stay;
    for &q in qualities {
        zero_edit_score += lut[q as usize].ln_hit;
    }
    if min_edits == 0 {
        return zero_edit_score;
    }

    // Fast O(n) lower bound on penalty without sorting when all qualities >= 20 (`ln_hit - ln_mis >= 5.69 > 2.302`):
    let mut min_q = 60_u8;
    for &q in qualities {
        let qc = q.clamp(2, 60);
        if qc < min_q {
            min_q = qc;
        }
    }
    if min_q >= 9 {
        // At Q=9, err=0.12589, ln_hit - ln_mis = -0.13455 - (-3.1709) = 3.036 > 2.302585!
        return zero_edit_score - (min_edits as f64) * gap_step_floor;
    }

    let mut per_pos: Vec<f64> = qualities
        .iter()
        .map(|&q| {
            let pe = lut[q as usize];
            (pe.ln_hit - pe.ln_mis).min(gap_step_floor)
        })
        .collect();
    per_pos.sort_by(|a, b| a.total_cmp(b));
    let k = min_edits.min(per_pos.len());
    let mut min_penalty: f64 = per_pos[..k].iter().sum();
    if min_edits > k {
        min_penalty += ((min_edits - k) as f64) * gap_step_floor;
    }
    zero_edit_score - min_penalty
}

/// Collects exact semi-global Myers edit distances ending at every text position `j = 1..=text.len()`
/// into `out` without inner-loop heap allocations for Illumina read lengths (`<= 192 bp`).
fn myers_end_edits_into(pattern: &[u8], text: &[u8], out: &mut Vec<usize>) {
    let m = pattern.len();
    let tlen = text.len();
    out.clear();
    if tlen == 0 {
        return;
    }
    if m == 0 {
        out.resize(tlen, 0);
        return;
    }
    out.reserve(tlen);

    if m <= 64 {
        let mut peq = [0_u64; 16];
        for (i, &pb) in pattern.iter().enumerate() {
            let pmask = base_iupac_mask(pb);
            for code in 0..16_u8 {
                if (pmask & code) != 0 {
                    peq[code as usize] |= 1_u64 << i;
                }
            }
        }
        let last_bit = 1_u64 << (m - 1);
        let valid_mask = if m == 64 { u64::MAX } else { (1_u64 << m) - 1 };
        let mut vp = valid_mask;
        let mut vn = 0_u64;
        let mut score = m;
        for &tb in text {
            let eq = peq[base_iupac_mask(tb) as usize];
            let xv = eq | vn;
            let xh = (((eq & vp).wrapping_add(vp)) ^ vp) | eq;
            let ph = vn | !(xh | vp);
            let mh = vp & xh;
            if (ph & last_bit) != 0 {
                score += 1;
            } else if (mh & last_bit) != 0 {
                score -= 1;
            }
            let ph_s = ph << 1;
            let mh_s = mh << 1;
            vn = (ph_s & xv) & valid_mask;
            vp = (mh_s | !(xv | ph_s)) & valid_mask;
            out.push(score);
        }
        return;
    }

    if m <= 320 {
        fn end_edits_fixed<const W: usize>(pattern: &[u8], text: &[u8], out: &mut Vec<usize>) {
            let m = pattern.len();
            let mut peq = [[0_u64; W]; 16];
            for (i, &pb) in pattern.iter().enumerate() {
                let w = i / 64;
                let bit = i % 64;
                let pmask = base_iupac_mask(pb);
                for code in 0..16_u8 {
                    if (pmask & code) != 0 {
                        peq[code as usize][w] |= 1_u64 << bit;
                    }
                }
            }
            let last_w = (m - 1) / 64;
            let last_bit = 1_u64 << ((m - 1) % 64);
            let mut valid_mask = [u64::MAX; W];
            for (w, slot) in valid_mask.iter_mut().enumerate() {
                let start = w * 64;
                if start >= m {
                    *slot = 0;
                } else if m - start < 64 {
                    *slot = (1_u64 << (m - start)) - 1;
                }
            }
            let mut vp = valid_mask;
            let mut vn = [0_u64; W];
            let mut score = m;
            for &tb in text {
                let eq = peq[base_iupac_mask(tb) as usize];
                let mut ph_shift_in = 0_u64;
                let mut mh_shift_in = 0_u64;
                let mut add_carry = false;
                for w in 0..W {
                    let xv = eq[w] | vn[w];
                    let a = eq[w] & vp[w];
                    let (sum1, c1) = a.overflowing_add(vp[w]);
                    let (sum2, c2) = sum1.overflowing_add(u64::from(add_carry));
                    add_carry = c1 || c2;
                    let xh = (sum2 ^ vp[w]) | eq[w];
                    let ph = (vn[w] | !(xh | vp[w])) & valid_mask[w];
                    let mh = vp[w] & xh;
                    if w == last_w {
                        if (ph & last_bit) != 0 {
                            score += 1;
                        } else if (mh & last_bit) != 0 {
                            score -= 1;
                        }
                    }
                    let next_ph_in = ph >> 63;
                    let next_mh_in = mh >> 63;
                    let ph_s = (ph << 1) | ph_shift_in;
                    let mh_s = (mh << 1) | mh_shift_in;
                    ph_shift_in = next_ph_in;
                    mh_shift_in = next_mh_in;
                    vn[w] = (ph_s & xv) & valid_mask[w];
                    vp[w] = (mh_s | !(xv | ph_s)) & valid_mask[w];
                }
                out.push(score);
            }
        }
        match m {
            65..=128 => end_edits_fixed::<2>(pattern, text, out),
            129..=192 => end_edits_fixed::<3>(pattern, text, out),
            193..=256 => end_edits_fixed::<4>(pattern, text, out),
            _ => end_edits_fixed::<5>(pattern, text, out),
        }
        return;
    }

    let words = m.div_ceil(64);
    let mut peq = vec![vec![0_u64; words]; 16];
    for (i, &pb) in pattern.iter().enumerate() {
        let w = i / 64;
        let bit = i % 64;
        let pmask = base_iupac_mask(pb);
        for code in 0..16_u8 {
            if (pmask & code) != 0 {
                peq[code as usize][w] |= 1_u64 << bit;
            }
        }
    }
    let last_w = words - 1;
    let last_bit = 1_u64 << ((m - 1) % 64);
    let mut valid_mask = vec![u64::MAX; words];
    let rem = m % 64;
    if rem != 0 {
        valid_mask[last_w] = (1_u64 << rem) - 1;
    }
    let mut vp = valid_mask.clone();
    let mut vn = vec![0_u64; words];
    let mut score = m;

    for &tb in text {
        let eq = &peq[base_iupac_mask(tb) as usize];
        let mut ph_shift_in = 0_u64;
        let mut mh_shift_in = 0_u64;
        let mut add_carry = false;
        for w in 0..words {
            let xv = eq[w] | vn[w];
            let a = eq[w] & vp[w];
            let (sum1, c1) = a.overflowing_add(vp[w]);
            let (sum2, c2) = sum1.overflowing_add(u64::from(add_carry));
            add_carry = c1 || c2;
            let xh = (sum2 ^ vp[w]) | eq[w];
            let ph = (vn[w] | !(xh | vp[w])) & valid_mask[w];
            let mh = vp[w] & xh;
            if w == last_w {
                if (ph & last_bit) != 0 {
                    score += 1;
                } else if (mh & last_bit) != 0 {
                    score -= 1;
                }
            }
            let next_ph_in = ph >> 63;
            let next_mh_in = mh >> 63;
            let ph_s = (ph << 1) | ph_shift_in;
            let mh_s = (mh << 1) | mh_shift_in;
            ph_shift_in = next_ph_in;
            mh_shift_in = next_mh_in;
            vn[w] = (ph_s & xv) & valid_mask[w];
            vp[w] = (mh_s | !(xv | ph_s)) & valid_mask[w];
        }
        out.push(score);
    }
}

/// Myers-localized bounded free-end Viterbi span finder: provably bit-identical (`0` ULPs)
/// to [`free_end_viterbi_spans_bounded_fast`], while restricting `O(n * m)` DP to active
/// windows when `haplotype.len() > 320`.
pub fn free_end_viterbi_spans_localized_fast(
    query: &[u8],
    qualities: &[u8],
    haplotype: &[u8],
    min_start0: usize,
    max_start0: usize,
) -> (f64, Vec<(f64, usize, usize, usize)>) {
    let n = query.len();
    let m = haplotype.len();
    let neg = f64::NEG_INFINITY;
    if n == 0 || m == 0 || min_start0 > max_start0 || min_start0 >= m {
        return (neg, Vec::new());
    }
    if m <= 320 {
        return free_end_viterbi_spans_bounded_fast(
            query, qualities, haplotype, min_start0, max_start0,
        );
    }

    let random = 0.25_f64.ln();
    let ln_100 = 100.0_f64.ln();
    let fit_floor = (n as f64) * random + ln_100;
    let zero_sc = viterbi_mate_upper_bound(qualities, 0);

    let intervals_opt: Option<Vec<(usize, usize)>> = LOCALIZED_SCRATCH.with(|cell| {
        let mut sc = cell.borrow_mut();
        let LocalizedScratch {
            end_edits,
            intervals,
        } = &mut *sc;
        myers_end_edits_into(query, haplotype, end_edits);
        let min_ed = end_edits.iter().copied().min().unwrap_or(n);

        let mut has_exact_valid_start = false;
        if min_ed == 0 {
            for (idx0, &ed) in end_edits.iter().enumerate() {
                let j = idx0 + 1;
                if ed == 0 && j >= n {
                    let s0 = j - n;
                    if s0 >= min_start0 && s0 <= max_start0 {
                        has_exact_valid_start = true;
                        break;
                    }
                }
            }
        }
        let cutoff = if has_exact_valid_start {
            fit_floor.max(zero_sc - 40.0)
        } else {
            fit_floor
        };
        if viterbi_mate_upper_bound(qualities, min_ed) < cutoff - 1e-9 {
            return Some(Vec::new());
        }

        let gap_step_floor = -(0.1_f64.ln());
        let max_loss = (zero_sc - cutoff).max(0.0);
        let max_del_slack = (max_loss / gap_step_floor).ceil() as usize + 4;

        // Lazy stack cache of exact `viterbi_mate_upper_bound(qualities, ed)` for `ed < 256` (`0`-ULP identical):
        let mut ub_cache = [f64::NAN; 256];
        intervals.clear();
        for (idx0, &ed) in end_edits.iter().enumerate() {
            let j = idx0 + 1;
            let ub_ed = if ed < 256 {
                let c = ub_cache[ed];
                if c.is_nan() {
                    let v = viterbi_mate_upper_bound(qualities, ed);
                    ub_cache[ed] = v;
                    v
                } else {
                    c
                }
            } else {
                viterbi_mate_upper_bound(qualities, ed)
            };
            if ub_ed >= cutoff - 1e-9 {
                let lo = j.saturating_sub(n + max_del_slack).max(min_start0);
                let hi = j.min(m);
                if lo < hi && lo <= max_start0 {
                    if let Some(last) = intervals.last_mut() {
                        if lo <= last.1 + 8 {
                            last.1 = last.1.max(hi);
                            continue;
                        }
                    }
                    intervals.push((lo, hi));
                }
            }
        }
        if intervals.is_empty() {
            return Some(Vec::new());
        }
        let total_cov: usize = intervals.iter().map(|(a, b)| b - a).sum();
        if total_cov * 4 >= m * 3 {
            return None;
        }
        Some(intervals.clone())
    });

    let Some(intervals) = intervals_opt else {
        return free_end_viterbi_spans_bounded_fast(
            query, qualities, haplotype, min_start0, max_start0,
        );
    };
    if intervals.is_empty() {
        return (neg, Vec::new());
    }

    let mut global_best = neg;
    let mut raw_spans: Vec<(f64, usize, usize, usize)> = Vec::new();
    for (lo, hi) in intervals {
        let sub_max_start = max_start0.min(hi - 1) - lo;
        let (sub_best, sub_spans) = free_end_viterbi_spans_bounded_fast(
            query,
            qualities,
            &haplotype[lo..hi],
            0,
            sub_max_start,
        );
        if sub_best > global_best {
            global_best = sub_best;
        }
        for (sc, s_min, s_max, end_rel) in sub_spans {
            raw_spans.push((sc, lo + s_min, lo + s_max, lo + end_rel));
        }
    }
    if !global_best.is_finite() {
        return (neg, Vec::new());
    }
    let window_cut = global_best - 40.0;
    raw_spans.retain(|&(sc, _, _, _)| sc >= window_cut && (sc - (n as f64) * random) >= ln_100);
    raw_spans.sort_by_key(|&(_, _, _, end0)| end0);
    raw_spans.dedup_by(|a, b| {
        if a.3 == b.3 {
            if a.0 > b.0 + 1e-12 {
                *b = *a;
            } else if (a.0 - b.0).abs() <= 1e-12 {
                b.1 = b.1.min(a.1);
                b.2 = b.2.max(a.2);
                b.0 = b.0.max(a.0);
            }
            true
        } else {
            false
        }
    });
    (global_best, raw_spans)
}

/// Myers-localized inward FR paired-end Viterbi scorer: provably bit-identical (`0` ULPs)
/// to [`free_end_viterbi_fr_pair_score_fast`] across arbitrary multi-kilobase contigs.
pub fn free_end_viterbi_fr_pair_score_localized(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    haplotype: &[u8],
) -> f64 {
    let m = haplotype.len();
    if m <= 320 {
        return free_end_viterbi_fr_pair_score_fast(q_fwd, qual_fwd, q_rev, qual_rev, haplotype);
    }
    let neg = f64::NEG_INFINITY;
    let (_, f_spans) = free_end_viterbi_spans_localized_fast(q_fwd, qual_fwd, haplotype, 0, m);
    if f_spans.is_empty() {
        return neg;
    }
    let (_, r_spans) = free_end_viterbi_spans_localized_fast(q_rev, qual_rev, haplotype, 0, m);
    if r_spans.is_empty() {
        return neg;
    }
    let mut best_pair = neg;
    let mut crossed_candidates: Vec<(f64, usize, usize)> = Vec::new();
    for &(sf, f0_min, _, f1) in &f_spans {
        for &(sr, _, r0_max, r1) in &r_spans {
            if f1 <= r1 {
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
                    free_end_viterbi_spans_localized_fast(q_fwd, qual_fwd, haplotype, 0, split).1
                };
                if f_sub.is_empty() {
                    continue;
                }
                let r_sub = if split == r0_max {
                    r_spans.clone()
                } else {
                    free_end_viterbi_spans_localized_fast(q_rev, qual_rev, haplotype, split, m).1
                };
                for &(sf, f0_s, _, f1) in &f_sub {
                    for &(sr, _, r0_s, r1) in &r_sub {
                        if f0_s <= r0_s && f1 <= r1 && sf + sr > best_pair {
                            best_pair = sf + sr;
                        }
                    }
                }
            }
        }
    }
    best_pair
}

/// Per-fragment `0`-ULP memoization cache for localized single-mate Viterbi sub-windows
/// across multi-variant background paths (`Stage 9R.0b`).
///
/// Keyed by `(is_rev_mate, sub_max_start, haplotype[lo..hi])` so any background SNP outside
/// `[lo..hi]` reuses the exact bit-identical `free_end_viterbi_spans_bounded_fast` result.
#[derive(Default)]
pub struct FragmentMateSliceCache {
    map: rustc_hash::FxHashMap<(bool, usize, Vec<u8>), (f64, Vec<(f64, usize, usize, usize)>)>,
}

impl FragmentMateSliceCache {
    #[inline]
    pub fn new() -> Self {
        Self {
            map: rustc_hash::FxHashMap::default(),
        }
    }
}

pub fn free_end_viterbi_spans_localized_cached(
    query: &[u8],
    qualities: &[u8],
    is_rev_mate: bool,
    haplotype: &[u8],
    min_start0: usize,
    max_start0: usize,
    cache: &mut FragmentMateSliceCache,
) -> (f64, Vec<(f64, usize, usize, usize)>) {
    let n = query.len();
    let m = haplotype.len();
    let neg = f64::NEG_INFINITY;
    if n == 0 || m == 0 || min_start0 > max_start0 || min_start0 >= m {
        return (neg, Vec::new());
    }
    if m <= 320 {
        if min_start0 == 0 && max_start0 >= m.saturating_sub(1) {
            let sub_max = m - 1;
            let key = (is_rev_mate, sub_max, haplotype.to_vec());
            if let Some(hit) = cache.map.get(&key) {
                return hit.clone();
            }
            let res =
                free_end_viterbi_spans_bounded_fast(query, qualities, haplotype, 0, max_start0);
            cache.map.insert(key, res.clone());
            return res;
        }
        return free_end_viterbi_spans_bounded_fast(
            query, qualities, haplotype, min_start0, max_start0,
        );
    }

    let random = 0.25_f64.ln();
    let ln_100 = 100.0_f64.ln();
    let fit_floor = (n as f64) * random + ln_100;
    let zero_sc = viterbi_mate_upper_bound(qualities, 0);

    let intervals_opt: Option<Vec<(usize, usize)>> = LOCALIZED_SCRATCH.with(|cell| {
        let mut sc = cell.borrow_mut();
        let LocalizedScratch {
            end_edits,
            intervals,
        } = &mut *sc;
        myers_end_edits_into(query, haplotype, end_edits);
        let min_ed = end_edits.iter().copied().min().unwrap_or(n);

        let mut has_exact_valid_start = false;
        if min_ed == 0 {
            for (idx0, &ed) in end_edits.iter().enumerate() {
                let j = idx0 + 1;
                if ed == 0 && j >= n {
                    let s0 = j - n;
                    if s0 >= min_start0 && s0 <= max_start0 {
                        has_exact_valid_start = true;
                        break;
                    }
                }
            }
        }
        let cutoff = if has_exact_valid_start {
            fit_floor.max(zero_sc - 40.0)
        } else {
            fit_floor
        };
        if viterbi_mate_upper_bound(qualities, min_ed) < cutoff - 1e-9 {
            return Some(Vec::new());
        }

        let gap_step_floor = -(0.1_f64.ln());
        let max_loss = (zero_sc - cutoff).max(0.0);
        let max_del_slack = (max_loss / gap_step_floor).ceil() as usize + 4;

        let mut ub_cache = [f64::NAN; 256];
        intervals.clear();
        for (idx0, &ed) in end_edits.iter().enumerate() {
            let j = idx0 + 1;
            let ub_ed = if ed < 256 {
                let c = ub_cache[ed];
                if c.is_nan() {
                    let v = viterbi_mate_upper_bound(qualities, ed);
                    ub_cache[ed] = v;
                    v
                } else {
                    c
                }
            } else {
                viterbi_mate_upper_bound(qualities, ed)
            };
            if ub_ed >= cutoff - 1e-9 {
                let lo = j.saturating_sub(n + max_del_slack).max(min_start0);
                let hi = j.min(m);
                if lo < hi && lo <= max_start0 {
                    if let Some(last) = intervals.last_mut() {
                        if lo <= last.1 + 8 {
                            last.1 = last.1.max(hi);
                            continue;
                        }
                    }
                    intervals.push((lo, hi));
                }
            }
        }
        if intervals.is_empty() {
            return Some(Vec::new());
        }
        let total_cov: usize = intervals.iter().map(|(a, b)| b - a).sum();
        if total_cov * 4 >= m * 3 {
            return None;
        }
        Some(intervals.clone())
    });

    let Some(intervals) = intervals_opt else {
        return free_end_viterbi_spans_bounded_fast(
            query, qualities, haplotype, min_start0, max_start0,
        );
    };
    if intervals.is_empty() {
        return (neg, Vec::new());
    }

    let mut global_best = neg;
    let mut raw_spans: Vec<(f64, usize, usize, usize)> = Vec::new();
    for (lo, hi) in intervals {
        let sub_max_start = max_start0.min(hi - 1) - lo;
        let slice = &haplotype[lo..hi];
        let key = (is_rev_mate, sub_max_start, slice.to_vec());
        let (sub_best, sub_spans) = if let Some(hit) = cache.map.get(&key) {
            hit.clone()
        } else {
            let computed =
                free_end_viterbi_spans_bounded_fast(query, qualities, slice, 0, sub_max_start);
            cache.map.insert(key, computed.clone());
            computed
        };
        if sub_best > global_best {
            global_best = sub_best;
        }
        for (sc, s_min, s_max, end_rel) in sub_spans {
            raw_spans.push((sc, lo + s_min, lo + s_max, lo + end_rel));
        }
    }
    if !global_best.is_finite() {
        return (neg, Vec::new());
    }
    let window_cut = global_best - 40.0;
    raw_spans.retain(|&(sc, _, _, _)| sc >= window_cut && (sc - (n as f64) * random) >= ln_100);
    raw_spans.sort_by_key(|&(_, _, _, end0)| end0);
    raw_spans.dedup_by(|a, b| {
        if a.3 == b.3 {
            if a.0 > b.0 + 1e-12 {
                *b = *a;
            } else if (a.0 - b.0).abs() <= 1e-12 {
                b.1 = b.1.min(a.1);
                b.2 = b.2.max(a.2);
                b.0 = b.0.max(a.0);
            }
            true
        } else {
            false
        }
    });
    (global_best, raw_spans)
}

pub fn free_end_viterbi_fr_pair_score_pruned_cached(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    haplotype: &[u8],
    cutoff_nats: f64,
    cache: &mut FragmentMateSliceCache,
) -> (f64, bool) {
    if cutoff_nats.is_finite() {
        let ed_f = myers_semiglobal_min_edits(q_fwd, haplotype);
        let ub_f = viterbi_mate_upper_bound(qual_fwd, ed_f);
        let random = 0.25_f64.ln();
        let ln_100 = 100.0_f64.ln();
        if ub_f - (q_fwd.len() as f64) * random < ln_100 - 1e-9 {
            return (f64::NEG_INFINITY, true);
        }
        let ed_r = myers_semiglobal_min_edits(q_rev, haplotype);
        let ub_r = viterbi_mate_upper_bound(qual_rev, ed_r);
        if ub_r - (q_rev.len() as f64) * random < ln_100 - 1e-9 {
            return (f64::NEG_INFINITY, true);
        }
        if ub_f + ub_r < cutoff_nats - 1e-9 {
            return (f64::NEG_INFINITY, true);
        }
    }
    let m = haplotype.len();
    if m <= 320 {
        return (
            free_end_viterbi_fr_pair_score_fast(q_fwd, qual_fwd, q_rev, qual_rev, haplotype),
            false,
        );
    }
    let neg = f64::NEG_INFINITY;
    let (_, f_spans) =
        free_end_viterbi_spans_localized_cached(q_fwd, qual_fwd, false, haplotype, 0, m, cache);
    if f_spans.is_empty() {
        return (neg, false);
    }
    let (_, r_spans) =
        free_end_viterbi_spans_localized_cached(q_rev, qual_rev, true, haplotype, 0, m, cache);
    if r_spans.is_empty() {
        return (neg, false);
    }
    let mut best_pair = neg;
    let mut crossed_candidates: Vec<(f64, usize, usize)> = Vec::new();
    for &(sf, f0_min, _, f1) in &f_spans {
        for &(sr, _, r0_max, r1) in &r_spans {
            if f1 <= r1 {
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
                        q_fwd, qual_fwd, false, haplotype, 0, split, cache,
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
                        q_rev, qual_rev, true, haplotype, split, m, cache,
                    )
                    .1
                };
                for &(sf, f0_s, _, f1) in &f_sub {
                    for &(sr, _, r0_s, r1) in &r_sub {
                        if f0_s <= r0_s && f1 <= r1 && sf + sr > best_pair {
                            best_pair = sf + sr;
                        }
                    }
                }
            }
        }
    }
    (best_pair, false)
}

/// Scores an inward FR read pair against `haplotype`, returning `f64::NEG_INFINITY` without
/// running Viterbi DP whenever the provably lossless Myers upper bound falls strictly below `cutoff_nats`.
pub fn free_end_viterbi_fr_pair_score_pruned(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    haplotype: &[u8],
    cutoff_nats: f64,
) -> (f64, bool) {
    if cutoff_nats.is_finite() {
        let ed_f = myers_semiglobal_min_edits(q_fwd, haplotype);
        let ub_f = viterbi_mate_upper_bound(qual_fwd, ed_f);
        let random = 0.25_f64.ln();
        let ln_100 = 100.0_f64.ln();
        if ub_f - (q_fwd.len() as f64) * random < ln_100 - 1e-9 {
            return (f64::NEG_INFINITY, true);
        }
        let ed_r = myers_semiglobal_min_edits(q_rev, haplotype);
        let ub_r = viterbi_mate_upper_bound(qual_rev, ed_r);
        if ub_r - (q_rev.len() as f64) * random < ln_100 - 1e-9 {
            return (f64::NEG_INFINITY, true);
        }
        if ub_f + ub_r < cutoff_nats - 1e-9 {
            return (f64::NEG_INFINITY, true);
        }
    }
    (
        free_end_viterbi_fr_pair_score_localized(q_fwd, qual_fwd, q_rev, qual_rev, haplotype),
        false,
    )
}

/// Bidirectional (`+` and `-` strand) inward FR decoy Pair-HMM / Viterbi scorer using a reusable
/// `thread_local!` reverse-complement buffer (`0` heap allocations, `0`-ULP identical to scoring
/// `haplotype` and `revcomp(haplotype)` sequentially).
#[allow(dead_code)]
pub fn free_end_viterbi_fr_pair_score_pruned_bidirectional(
    q_fwd: &[u8],
    qual_fwd: &[u8],
    q_rev: &[u8],
    qual_rev: &[u8],
    haplotype: &[u8],
    cutoff_nats: f64,
) -> f64 {
    let (sc_fwd, _) = free_end_viterbi_fr_pair_score_pruned(
        q_fwd,
        qual_fwd,
        q_rev,
        qual_rev,
        haplotype,
        cutoff_nats,
    );
    let sc_rev = DECOY_RC_SCRATCH.with(|cell| {
        let mut rc_buf = cell.borrow_mut();
        rc_buf.clear();
        rc_buf.extend(
            haplotype
                .iter()
                .rev()
                .map(|&b| match b.to_ascii_uppercase() {
                    b'A' => b'T',
                    b'T' => b'A',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'N',
                }),
        );
        free_end_viterbi_fr_pair_score_pruned(
            q_fwd,
            qual_fwd,
            q_rev,
            qual_rev,
            &rc_buf,
            cutoff_nats,
        )
        .0
    });
    sc_fwd.max(sc_rev)
}

/// Disjoint 12-mer pigeonhole lower bound (`Stage 1a'`) + precomputed const-generic Myers
/// `[u64; 1..=5]` `peq` and `viterbi_mate_upper_bound` table (`Stage 9C.1b`).
///
/// Provably `0`-ULP bit-identical to [`free_end_viterbi_fr_pair_score_pruned_bidirectional`]
/// while screening uncapped decoy window lists without per-window `peq` or Phred-bound recomputation.
pub struct PrecomputedMateBound<'a> {
    pub query: &'a [u8],
    pub qual: &'a [u8],
    pub fit_floor: f64,
    ub_by_edit: Vec<f64>,
    disjoint_12mers: [u32; 8],
    n_12mers: usize,
    peq_5w: [[u64; 5]; 16],
}

impl<'a> PrecomputedMateBound<'a> {
    pub fn new(query: &'a [u8], qual: &'a [u8]) -> Self {
        let m = query.len();
        let random = 0.25_f64.ln();
        let ln_100 = 100.0_f64.ln();
        let fit_floor = (m as f64) * random + ln_100;
        let ub_by_edit: Vec<f64> = (0..=m)
            .map(|ed| viterbi_mate_upper_bound(qual, ed))
            .collect();

        let mut disjoint_12mers = [0_u32; 8];
        let mut n_12mers = 0_usize;
        let mut pos = 0_usize;
        while pos + 12 <= m && n_12mers < 8 {
            let mut kmer = 0_u32;
            let mut ok = true;
            for &b in &query[pos..pos + 12] {
                let code = match b.to_ascii_uppercase() {
                    b'A' => 0_u32,
                    b'C' => 1_u32,
                    b'G' => 2_u32,
                    b'T' => 3_u32,
                    _ => {
                        ok = false;
                        break;
                    }
                };
                kmer = (kmer << 2) | code;
            }
            if ok {
                disjoint_12mers[n_12mers] = kmer;
                n_12mers += 1;
                pos += 12;
            } else {
                pos += 1;
            }
        }

        let mut peq_5w = [[0_u64; 5]; 16];
        if m <= 320 {
            for (i, &pb) in query.iter().enumerate() {
                let w = i / 64;
                let bit = i % 64;
                let pmask = base_iupac_mask(pb);
                for code in 0..16_u8 {
                    if (pmask & code) != 0 {
                        peq_5w[code as usize][w] |= 1_u64 << bit;
                    }
                }
            }
        }

        Self {
            query,
            qual,
            fit_floor,
            ub_by_edit,
            disjoint_12mers,
            n_12mers,
            peq_5w,
        }
    }

    /// Exact mathematical pigeonhole lower bound on `myers_semiglobal_min_edits(self.query, text)`:
    /// returns `0` immediately whenever `text` contains any non-ACGT (`'N'`/IUPAC) ambiguity symbol;
    /// otherwise counts how many pairwise-disjoint ACGT `12-mer` blocks of `self.query` are absent
    /// from `text` (`missing_blocks <= myers_semiglobal_min_edits`).
    #[inline]
    pub fn pigeonhole_min_edits_lb(&self, text: &[u8]) -> usize {
        if self.n_12mers == 0 || text.len() < 12 {
            if text.is_empty() {
                return self.query.len();
            }
            return 0;
        }
        let mut found_mask: u8 = 0;
        let all_mask: u8 = if self.n_12mers == 8 {
            u8::MAX
        } else {
            (1_u8 << self.n_12mers) - 1
        };
        let mut rolling = 0_u32;
        for (idx, &tb) in text.iter().enumerate() {
            let code = match tb {
                b'A' | b'a' => 0_u32,
                b'C' | b'c' => 1_u32,
                b'G' | b'g' => 2_u32,
                b'T' | b't' => 3_u32,
                _ => return 0,
            };
            rolling = ((rolling << 2) | code) & 0x00FF_FFFF;
            if idx + 1 >= 12 {
                for (k, &kmer) in self.disjoint_12mers.iter().enumerate().take(self.n_12mers) {
                    if kmer == rolling {
                        found_mask |= 1_u8 << k;
                    }
                }
                if found_mask == all_mask {
                    return 0;
                }
            }
        }
        (all_mask & !found_mask).count_ones() as usize
    }

    #[inline]
    pub fn upper_bound_for_edits(&self, edits: usize) -> f64 {
        self.ub_by_edit[edits.min(self.ub_by_edit.len().saturating_sub(1))]
    }

    #[inline]
    pub fn min_edits(&self, text: &[u8]) -> usize {
        let m = self.query.len();
        if m == 0 {
            return 0;
        }
        if text.is_empty() {
            return m;
        }
        fn run_pre<const W: usize>(m: usize, peq: &[[u64; 5]; 16], text: &[u8]) -> usize {
            let last_w = (m - 1) / 64;
            let last_bit = 1_u64 << ((m - 1) % 64);
            let mut valid_mask = [u64::MAX; W];
            for (w, slot) in valid_mask.iter_mut().enumerate() {
                let start = w * 64;
                if start >= m {
                    *slot = 0;
                } else if m - start < 64 {
                    *slot = (1_u64 << (m - start)) - 1;
                }
            }
            let mut vp = valid_mask;
            let mut vn = [0_u64; W];
            let mut score = m;
            let mut best = m;
            for &tb in text {
                let eq = &peq[base_iupac_mask(tb) as usize];
                let mut ph_shift_in = 0_u64;
                let mut mh_shift_in = 0_u64;
                let mut add_carry = false;
                for w in 0..W {
                    let xv = eq[w] | vn[w];
                    let a = eq[w] & vp[w];
                    let (sum1, c1) = a.overflowing_add(vp[w]);
                    let (sum2, c2) = sum1.overflowing_add(u64::from(add_carry));
                    add_carry = c1 || c2;
                    let xh = (sum2 ^ vp[w]) | eq[w];
                    let ph = (vn[w] | !(xh | vp[w])) & valid_mask[w];
                    let mh = vp[w] & xh;
                    if w == last_w {
                        if (ph & last_bit) != 0 {
                            score += 1;
                        } else if (mh & last_bit) != 0 {
                            score -= 1;
                        }
                    }
                    let next_ph_in = ph >> 63;
                    let next_mh_in = mh >> 63;
                    let ph_s = (ph << 1) | ph_shift_in;
                    let mh_s = (mh << 1) | mh_shift_in;
                    ph_shift_in = next_ph_in;
                    mh_shift_in = next_mh_in;
                    vn[w] = (ph_s & xv) & valid_mask[w];
                    vp[w] = (mh_s | !(xv | ph_s)) & valid_mask[w];
                }
                if score < best {
                    best = score;
                    if best == 0 {
                        return 0;
                    }
                }
            }
            best
        }
        match m {
            1..=64 => run_pre::<1>(m, &self.peq_5w, text),
            65..=128 => run_pre::<2>(m, &self.peq_5w, text),
            129..=192 => run_pre::<3>(m, &self.peq_5w, text),
            193..=256 => run_pre::<4>(m, &self.peq_5w, text),
            257..=320 => run_pre::<5>(m, &self.peq_5w, text),
            _ => myers_multiword(self.query, text),
        }
    }

    #[inline]
    pub fn score_pair_pruned_unidir(
        fwd: &Self,
        rev: &Self,
        haplotype: &[u8],
        cutoff_nats: f64,
    ) -> (f64, bool) {
        if cutoff_nats.is_finite() {
            let lb_f = fwd.pigeonhole_min_edits_lb(haplotype);
            if fwd.upper_bound_for_edits(lb_f) < fwd.fit_floor - 1e-9 {
                return (f64::NEG_INFINITY, true);
            }
            let ed_f = fwd.min_edits(haplotype);
            let ub_f = fwd.upper_bound_for_edits(ed_f);
            if ub_f < fwd.fit_floor - 1e-9 {
                return (f64::NEG_INFINITY, true);
            }
            let lb_r = rev.pigeonhole_min_edits_lb(haplotype);
            let ub_r_lb = rev.upper_bound_for_edits(lb_r);
            if ub_r_lb < rev.fit_floor - 1e-9 || ub_f + ub_r_lb < cutoff_nats - 1e-9 {
                return (f64::NEG_INFINITY, true);
            }
            let ed_r = rev.min_edits(haplotype);
            let ub_r = rev.upper_bound_for_edits(ed_r);
            if ub_r < rev.fit_floor - 1e-9 || ub_f + ub_r < cutoff_nats - 1e-9 {
                return (f64::NEG_INFINITY, true);
            }
        }
        (
            free_end_viterbi_fr_pair_score_localized(
                fwd.query, fwd.qual, rev.query, rev.qual, haplotype,
            ),
            false,
        )
    }

    #[inline]
    pub fn score_pair_pruned_bidir(
        fwd: &Self,
        rev: &Self,
        haplotype: &[u8],
        cutoff_nats: f64,
    ) -> f64 {
        let (sc_fwd, _) = Self::score_pair_pruned_unidir(fwd, rev, haplotype, cutoff_nats);
        let sc_rev = DECOY_RC_SCRATCH.with(|cell| {
            let mut rc_buf = cell.borrow_mut();
            rc_buf.clear();
            rc_buf.extend(
                haplotype
                    .iter()
                    .rev()
                    .map(|&b| match b.to_ascii_uppercase() {
                        b'A' => b'T',
                        b'T' => b'A',
                        b'C' => b'G',
                        b'G' => b'C',
                        _ => b'N',
                    }),
            );
            Self::score_pair_pruned_unidir(fwd, rev, &rc_buf, cutoff_nats).0
        });
        sc_fwd.max(sc_rev)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn logsum(values: &[f64]) -> f64 {
        let maximum = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if maximum == f64::NEG_INFINITY {
            maximum
        } else {
            maximum + values.iter().map(|v| (v - maximum).exp()).sum::<f64>().ln()
        }
    }

    pub(crate) fn hmm(query: &[u8], qualities: &[u8], haplotype: &[u8]) -> f64 {
        let m = haplotype.len();
        let neg = f64::NEG_INFINITY;
        let (stay, open, extend, close) = (
            (1.0_f64 - 2.0e-4).ln(),
            1e-4_f64.ln(),
            0.1_f64.ln(),
            0.9_f64.ln(),
        );
        let random = 0.25_f64.ln();
        let mut previous = vec![[neg; 3]; m + 1];
        previous[0][0] = 0.0;
        for j in 1..=m {
            previous[j][2] = logsum(&[previous[j - 1][0] + open, previous[j - 1][2] + extend]);
        }
        for (i, &base) in query.iter().enumerate() {
            let mut current = vec![[neg; 3]; m + 1];
            let error = 10.0_f64.powf(-(qualities[i].clamp(2, 60) as f64) / 10.0);
            for j in 0..=m {
                current[j][1] = random + logsum(&[previous[j][0] + open, previous[j][1] + extend]);
                if j > 0 {
                    current[j][2] = logsum(&[current[j - 1][0] + open, current[j - 1][2] + extend]);
                    let emission = if base == haplotype[j - 1] {
                        1.0 - error
                    } else {
                        error / 3.0
                    };
                    current[j][0] = emission.ln()
                        + logsum(&[
                            previous[j - 1][0] + stay,
                            previous[j - 1][1] + close,
                            previous[j - 1][2] + close,
                        ]);
                }
            }
            previous = current;
        }
        logsum(&previous[m])
    }

    pub(crate) fn free_end_viterbi_spans_bounded(
        query: &[u8],
        qualities: &[u8],
        haplotype: &[u8],
        min_start0: usize,
        max_start0: usize,
    ) -> (f64, Vec<(f64, usize, usize, usize)>) {
        let n = query.len();
        let m = haplotype.len();
        let neg = f64::NEG_INFINITY;
        if n == 0 || m == 0 || min_start0 > max_start0 || min_start0 >= m {
            return (neg, Vec::new());
        }
        let (stay, open, extend, close) = (
            (1.0_f64 - 2.0e-4).ln(),
            1e-4_f64.ln(),
            0.1_f64.ln(),
            0.9_f64.ln(),
        );
        let random = 0.25_f64.ln();
        let eps = 1e-12_f64;

        let err0 = 10.0_f64.powf(-(qualities[0].clamp(2, 60) as f64) / 10.0);
        let (m0_hit, m0_mis) = ((1.0 - err0).ln(), (err0 / 3.0).ln());

        let mut vm = vec![neg; m + 1];
        let mut vi = vec![neg; m + 1];
        let mut vd = vec![neg; m + 1];
        let mut min_m = vec![0usize; m + 1];
        let mut max_m = vec![0usize; m + 1];
        let mut min_i = vec![0usize; m + 1];
        let mut max_i = vec![0usize; m + 1];
        let mut min_d = vec![0usize; m + 1];
        let mut max_d = vec![0usize; m + 1];

        for j in 1..=m {
            let s0 = j - 1;
            if s0 >= min_start0 && s0 <= max_start0 {
                vm[j] = if query[0] == haplotype[s0] {
                    m0_hit
                } else {
                    m0_mis
                };
                min_m[j] = s0;
                max_m[j] = s0;
            }
        }
        if n > 1 {
            for j in 2..=m {
                let c_open = vm[j - 1] + open;
                let c_ext = vd[j - 1] + extend;
                let best = c_open.max(c_ext);
                if best.is_finite() {
                    let mut lo = usize::MAX;
                    let mut hi = 0usize;
                    if (c_open - best).abs() <= eps {
                        lo = lo.min(min_m[j - 1]);
                        hi = hi.max(max_m[j - 1]);
                    }
                    if (c_ext - best).abs() <= eps {
                        lo = lo.min(min_d[j - 1]);
                        hi = hi.max(max_d[j - 1]);
                    }
                    vd[j] = best;
                    min_d[j] = lo;
                    max_d[j] = hi;
                }
            }
        }

        for i in 1..n {
            let base = query[i];
            let err = 10.0_f64.powf(-(qualities[i].clamp(2, 60) as f64) / 10.0);
            let (em_hit, em_mis) = ((1.0 - err).ln(), (err / 3.0).ln());

            let mut cur_m = vec![neg; m + 1];
            let mut cur_i = vec![neg; m + 1];
            let mut cur_d = vec![neg; m + 1];
            let mut cmin_m = vec![0usize; m + 1];
            let mut cmax_m = vec![0usize; m + 1];
            let mut cmin_i = vec![0usize; m + 1];
            let mut cmax_i = vec![0usize; m + 1];
            let mut cmin_d = vec![0usize; m + 1];
            let mut cmax_d = vec![0usize; m + 1];

            for j in 1..=m {
                if i + 1 < n {
                    let io = vm[j] + open;
                    let ie = vi[j] + extend;
                    let best_ins = io.max(ie);
                    if best_ins.is_finite() {
                        let mut lo = usize::MAX;
                        let mut hi = 0usize;
                        if (io - best_ins).abs() <= eps {
                            lo = lo.min(min_m[j]);
                            hi = hi.max(max_m[j]);
                        }
                        if (ie - best_ins).abs() <= eps {
                            lo = lo.min(min_i[j]);
                            hi = hi.max(max_i[j]);
                        }
                        cur_i[j] = random + best_ins;
                        cmin_i[j] = lo;
                        cmax_i[j] = hi;
                    }
                }

                let tm = vm[j - 1] + stay;
                let ti = vi[j - 1] + close;
                let td = vd[j - 1] + close;
                let best_prev = tm.max(ti).max(td);
                if best_prev.is_finite() {
                    let mut lo = usize::MAX;
                    let mut hi = 0usize;
                    if (tm - best_prev).abs() <= eps {
                        lo = lo.min(min_m[j - 1]);
                        hi = hi.max(max_m[j - 1]);
                    }
                    if (ti - best_prev).abs() <= eps {
                        lo = lo.min(min_i[j - 1]);
                        hi = hi.max(max_i[j - 1]);
                    }
                    if (td - best_prev).abs() <= eps {
                        lo = lo.min(min_d[j - 1]);
                        hi = hi.max(max_d[j - 1]);
                    }
                    let emit = if base == haplotype[j - 1] {
                        em_hit
                    } else {
                        em_mis
                    };
                    cur_m[j] = emit + best_prev;
                    cmin_m[j] = lo;
                    cmax_m[j] = hi;
                }

                if i + 1 < n && j >= 2 {
                    let do_p = cur_m[j - 1] + open;
                    let de_p = cur_d[j - 1] + extend;
                    let best_del = do_p.max(de_p);
                    if best_del.is_finite() {
                        let mut lo = usize::MAX;
                        let mut hi = 0usize;
                        if (do_p - best_del).abs() <= eps {
                            lo = lo.min(cmin_m[j - 1]);
                            hi = hi.max(cmax_m[j - 1]);
                        }
                        if (de_p - best_del).abs() <= eps {
                            lo = lo.min(cmin_d[j - 1]);
                            hi = hi.max(cmax_d[j - 1]);
                        }
                        cur_d[j] = best_del;
                        cmin_d[j] = lo;
                        cmax_d[j] = hi;
                    }
                }
            }
            vm = cur_m;
            vi = cur_i;
            vd = cur_d;
            min_m = cmin_m;
            max_m = cmax_m;
            min_i = cmin_i;
            max_i = cmax_i;
            min_d = cmin_d;
            max_d = cmax_d;
        }

        let best = vm[1..=m].iter().copied().fold(neg, f64::max);
        if !best.is_finite() {
            return (neg, Vec::new());
        }
        let threshold = 100.0_f64.ln();
        let fit = best - (n as f64) * random;
        if fit < threshold {
            return (neg, Vec::new());
        }
        let window_cut = best - 40.0;
        let mut spans = Vec::new();
        for j in 1..=m {
            let sc = vm[j];
            if sc >= window_cut && (sc - (n as f64) * random) >= threshold {
                spans.push((sc, min_m[j], max_m[j], j));
            }
        }
        (best, spans)
    }

    pub(crate) fn free_end_viterbi_fr_pair_score(
        q_fwd: &[u8],
        qual_fwd: &[u8],
        q_rev: &[u8],
        qual_rev: &[u8],
        haplotype: &[u8],
    ) -> f64 {
        let m = haplotype.len();
        let neg = f64::NEG_INFINITY;
        let (_, f_spans) = free_end_viterbi_spans_bounded(q_fwd, qual_fwd, haplotype, 0, m);
        if f_spans.is_empty() {
            return neg;
        }
        let (_, r_spans) = free_end_viterbi_spans_bounded(q_rev, qual_rev, haplotype, 0, m);
        if r_spans.is_empty() {
            return neg;
        }
        let mut best_pair = neg;
        let mut crossed_candidates: Vec<(f64, usize, usize)> = Vec::new();
        for &(sf, f0_min, _, f1) in &f_spans {
            for &(sr, _, r0_max, r1) in &r_spans {
                if f1 <= r1 {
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
                        free_end_viterbi_spans_bounded(q_fwd, qual_fwd, haplotype, 0, split).1
                    };
                    if f_sub.is_empty() {
                        continue;
                    }
                    let r_sub = if split == r0_max {
                        r_spans.clone()
                    } else {
                        free_end_viterbi_spans_bounded(q_rev, qual_rev, haplotype, split, m).1
                    };
                    for &(sf, f0_s, _, f1) in &f_sub {
                        for &(sr, _, r0_s, r1) in &r_sub {
                            if f1 <= r1 && f0_s <= r0_s && sf + sr > best_pair {
                                best_pair = sf + sr;
                            }
                        }
                    }
                }
            }
        }
        best_pair
    }

    fn textbook_semiglobal_edit_distance(pattern: &[u8], text: &[u8]) -> usize {
        let m = pattern.len();
        if m == 0 {
            return 0;
        }
        let mut prev: Vec<usize> = (0..=m).collect();
        let mut curr = vec![0_usize; m + 1];
        let mut best = m;
        for &tb in text {
            curr[0] = 0; // free start on text
            for i in 1..=m {
                let cost = usize::from(!iupac_compatible(pattern[i - 1], tb));
                curr[i] = (prev[i] + 1).min(curr[i - 1] + 1).min(prev[i - 1] + cost);
            }
            best = best.min(curr[m]);
            std::mem::swap(&mut prev, &mut curr);
        }
        best
    }

    fn lcg_next(state: &mut u64) -> u64 {
        *state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        *state
    }

    fn random_dna(state: &mut u64, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        (0..len)
            .map(|_| BASES[((lcg_next(state) >> 32) & 3) as usize])
            .collect()
    }

    #[test]
    fn hmm_fast_exact_is_zero_ulp_bit_identical_to_reference_hmm() {
        let mut rng = 0x2026_1203_CAFE_BEEF_u64;
        for trial in 0..300 {
            let qlen = 12 + (lcg_next(&mut rng) as usize % 155);
            let hlen = qlen + (lcg_next(&mut rng) as usize % 180);
            let hap = random_dna(&mut rng, hlen);
            let mut query = if trial % 3 == 0 {
                let off = lcg_next(&mut rng) as usize % (hlen - qlen + 1);
                hap[off..off + qlen].to_vec()
            } else {
                random_dna(&mut rng, qlen)
            };
            // Inject substitutions and indels:
            let edits = lcg_next(&mut rng) as usize % 8;
            for _ in 0..edits {
                if !query.is_empty() {
                    let pos = lcg_next(&mut rng) as usize % query.len();
                    query[pos] = b"ACGT"[(lcg_next(&mut rng) as usize) & 3];
                }
            }
            let quals: Vec<u8> = (0..query.len())
                .map(|_| 2 + (lcg_next(&mut rng) as u8 % 55))
                .collect();
            let ref_sc = hmm(&query, &quals, &hap);
            let fast_sc = hmm_fast_exact(&query, &quals, &hap);
            assert_eq!(
                fast_sc.to_bits(),
                ref_sc.to_bits(),
                "HMM ULP mismatch on trial {trial}: fast={fast_sc} vs ref={ref_sc}"
            );
        }
    }

    #[test]
    fn viterbi_fast_is_zero_ulp_bit_identical_to_reference_viterbi() {
        let mut rng = 0x9E37_79B9_7F4A_7C15_u64;
        for trial in 0..250 {
            let hlen = 260 + (lcg_next(&mut rng) as usize % 160);
            let hap = random_dna(&mut rng, hlen);
            let rlen = 60 + (lcg_next(&mut rng) as usize % 92);
            let f0 = lcg_next(&mut rng) as usize % 60;
            let r0 = (f0 + (lcg_next(&mut rng) as usize % 90)).min(hlen - rlen - 8);
            let mut qf = hap[f0..f0 + rlen].to_vec();
            let qr = hap[r0..r0 + rlen].to_vec();
            for k in 0..(trial % 4) {
                let idx = (k * 17 + 5) % rlen;
                qf[idx] = b"TGCA"[k & 3];
            }
            if trial % 5 == 0 {
                // Simulate 4 bp indel inside query
                qf.drain(20..24);
                qf.extend_from_slice(&hap[f0 + rlen..f0 + rlen + 4]);
            }
            let qf_qual: Vec<u8> = (0..qf.len())
                .map(|_| 5 + (lcg_next(&mut rng) as u8 % 38))
                .collect();
            let qr_qual: Vec<u8> = (0..qr.len())
                .map(|_| 5 + (lcg_next(&mut rng) as u8 % 38))
                .collect();

            let (b_ref, sp_ref) = free_end_viterbi_spans_bounded(&qf, &qf_qual, &hap, 0, hlen);
            let (b_fast, sp_fast) =
                free_end_viterbi_spans_bounded_fast(&qf, &qf_qual, &hap, 0, hlen);
            assert_eq!(b_fast.to_bits(), b_ref.to_bits(), "span best trial {trial}");
            assert_eq!(sp_fast, sp_ref, "spans vector trial {trial}");

            let pair_ref = free_end_viterbi_fr_pair_score(&qf, &qf_qual, &qr, &qr_qual, &hap);
            let pair_fast = free_end_viterbi_fr_pair_score_fast(&qf, &qf_qual, &qr, &qr_qual, &hap);
            assert_eq!(
                pair_fast.to_bits(),
                pair_ref.to_bits(),
                "pair Viterbi ULP mismatch trial {trial}"
            );
        }
    }

    #[test]
    fn myers_semiglobal_matches_textbook_dp_across_1_to_3_and_multiword_lengths() {
        let mut rng = 0xA5A5_5A5A_F0F0_0F0F_u64;
        // Test critical word boundaries: 1, 31, 63, 64, 65, 99, 100, 127, 128, 129, 148, 150, 191, 192, 193, 220
        let lengths = [
            1, 8, 31, 63, 64, 65, 75, 99, 100, 127, 128, 129, 148, 150, 191, 192, 193, 220,
        ];
        for &plen in &lengths {
            for case in 0..16 {
                let tlen = plen + 40 + (lcg_next(&mut rng) as usize % 180);
                let mut text = random_dna(&mut rng, tlen);
                let pat = if case % 2 == 0 {
                    let start = lcg_next(&mut rng) as usize % (tlen - plen);
                    let mut p = text[start..start + plen].to_vec();
                    let muts = case / 2;
                    for _ in 0..muts {
                        let idx = lcg_next(&mut rng) as usize % p.len();
                        p[idx] = b"ACGT"[(lcg_next(&mut rng) as usize) & 3];
                    }
                    if case == 6 && p.len() > 15 {
                        p.remove(p.len() / 2);
                        p.push(b'A');
                    }
                    p
                } else {
                    random_dna(&mut rng, plen)
                };
                if case == 4 && tlen > 20 {
                    // Plant IUPAC ambiguity symbol in text
                    text[10] = b'S';
                }
                let expected = textbook_semiglobal_edit_distance(&pat, &text);
                let actual = myers_semiglobal_min_edits(&pat, &text);
                assert_eq!(
                    actual, expected,
                    "Myers mismatch at plen={plen}, case={case}: got {actual}, expected {expected}"
                );
            }
        }
    }

    #[test]
    fn myers_viterbi_upper_bound_and_pruning_are_provably_lossless() {
        let mut rng = 0x1234_5678_9ABC_DEF0_u64;
        for trial in 0..400 {
            let hlen = 240 + (lcg_next(&mut rng) as usize % 120);
            let hap = random_dna(&mut rng, hlen);
            let qlen = 50 + (lcg_next(&mut rng) as usize % 102);
            let mut q = if trial % 2 == 0 {
                let off = lcg_next(&mut rng) as usize % (hlen - qlen);
                hap[off..off + qlen].to_vec()
            } else {
                random_dna(&mut rng, qlen)
            };
            let n_mut = lcg_next(&mut rng) as usize % 14;
            for _ in 0..n_mut {
                let idx = lcg_next(&mut rng) as usize % qlen;
                q[idx] = b"ACGT"[(lcg_next(&mut rng) as usize) & 3];
            }
            if trial % 4 == 1 && qlen > 30 {
                // Plant a 6 bp deletion or insertion
                q.drain(12..18);
                q.extend_from_slice(b"ACGTAC");
            }
            let quals: Vec<u8> = (0..q.len())
                .map(|_| {
                    if trial % 7 == 0 {
                        2 + (lcg_next(&mut rng) as u8 % 15)
                    } else {
                        20 + (lcg_next(&mut rng) as u8 % 22)
                    }
                })
                .collect();

            let edits = myers_semiglobal_min_edits(&q, &hap);
            let ub = viterbi_mate_upper_bound(&quals, edits);
            let (actual, _) = free_end_viterbi_spans_bounded_fast(&q, &quals, &hap, 0, hlen);
            if actual.is_finite() {
                assert!(
                    ub + 1e-11 >= actual,
                    "Upper bound violated on trial {trial}: edits={edits}, ub={ub}, actual={actual}"
                );
            }
        }
    }

    #[test]
    fn iupac_marker_masking_yields_exact_zero_log_odds_and_allele_symmetry() {
        let left = b"GCTAGCTAGCTGATCGATCGTAGCTAGCTAGC";
        let right = b"ATCGATCGATCGTAGCTAGCTAGCGATCGATC";
        // Focal 5 bp insertion + held-out C/G cis-SNP at offset 10 in `right` masked as IUPAC 'S':
        let mut target_ref = left.to_vec();
        target_ref.push(b'T');
        target_ref.extend_from_slice(right);
        let snp_idx_ref = left.len() + 1 + 10;
        target_ref[snp_idx_ref] = iupac_union_byte(b'C', b'G');

        let mut target_alt = left.to_vec();
        target_alt.extend_from_slice(b"TGGCCA");
        target_alt.extend_from_slice(right);
        let snp_idx_alt = left.len() + 6 + 10;
        target_alt[snp_idx_alt] = iupac_union_byte(b'C', b'G');

        // Read overlapping ONLY the masked cis-SNP (not the focal indel):
        let mut r_with_c = right.to_vec();
        r_with_c[10] = b'C';
        let mut r_with_g = right.to_vec();
        r_with_g[10] = b'G';
        let quals = vec![37_u8; right.len()];

        let (vc_ref, _) = free_end_viterbi_spans_bounded_fast(
            &r_with_c,
            &quals,
            &target_ref,
            0,
            target_ref.len(),
        );
        let (vc_alt, _) = free_end_viterbi_spans_bounded_fast(
            &r_with_c,
            &quals,
            &target_alt,
            0,
            target_alt.len(),
        );
        let (vg_ref, _) = free_end_viterbi_spans_bounded_fast(
            &r_with_g,
            &quals,
            &target_ref,
            0,
            target_ref.len(),
        );
        let (vg_alt, _) = free_end_viterbi_spans_bounded_fast(
            &r_with_g,
            &quals,
            &target_alt,
            0,
            target_alt.len(),
        );
        // 1. Viterbi optimal-path score is 0-ULP bit-identical for C vs G on both Target_REF and Target_ALT,
        //    and gives exact 0.0 focal log-odds for both alleles:
        assert_eq!(vc_ref.to_bits(), vg_ref.to_bits());
        assert_eq!(vc_alt.to_bits(), vg_alt.to_bits());
        assert_eq!(vc_alt - vc_ref, 0.0);
        assert_eq!(vg_alt - vg_ref, 0.0);

        // 2. Forward Pair-HMM (global haplotype length): C vs G on the masked SNP yields identical
        //    ALT-vs-REF log-odds (0.0 discrimination from the held-out marker allele):
        let c_ref = hmm_fast_exact(&r_with_c, &quals, &target_ref);
        let c_alt = hmm_fast_exact(&r_with_c, &quals, &target_alt);
        let g_ref = hmm_fast_exact(&r_with_g, &quals, &target_ref);
        let g_alt = hmm_fast_exact(&r_with_g, &quals, &target_alt);
        assert!(((c_alt - c_ref) - (g_alt - g_ref)).abs() < 1e-6);
    }

    #[test]
    fn viterbi_localized_is_zero_ulp_bit_identical_on_multikb_contigs() {
        let mut rng = 0xCAFE_F00D_DEAD_BEEF_u64;
        for trial in 0..120 {
            let hlen = 900 + (lcg_next(&mut rng) as usize % 1200);
            let hap = random_dna(&mut rng, hlen);
            let rlen = 75 + (lcg_next(&mut rng) as usize % 76);
            let f0 = 100 + (lcg_next(&mut rng) as usize % 500);
            let r0 = (f0 + (lcg_next(&mut rng) as usize % 250)).min(hlen - rlen - 10);
            let mut qf = hap[f0..f0 + rlen].to_vec();
            let mut qr = hap[r0..r0 + rlen].to_vec();
            for k in 0..(trial % 5) {
                qf[(k * 19 + 3) % rlen] = b"GATC"[k & 3];
                qr[(k * 23 + 7) % rlen] = b"CTAG"[k & 3];
            }
            if trial % 4 == 0 {
                qf.drain(15..20);
                qf.extend_from_slice(&hap[f0 + rlen..f0 + rlen + 5]);
            }
            let qf_q: Vec<u8> = (0..qf.len())
                .map(|_| 15 + (lcg_next(&mut rng) as u8 % 26))
                .collect();
            let qr_q: Vec<u8> = (0..qr.len())
                .map(|_| 15 + (lcg_next(&mut rng) as u8 % 26))
                .collect();
            let full = free_end_viterbi_fr_pair_score(&qf, &qf_q, &qr, &qr_q, &hap);
            let loc = free_end_viterbi_fr_pair_score_localized(&qf, &qf_q, &qr, &qr_q, &hap);
            assert_eq!(
                loc.to_bits(),
                full.to_bits(),
                "Localized Viterbi ULP mismatch on multikb trial {trial}: loc={loc} vs full={full}"
            );
        }
    }
}
