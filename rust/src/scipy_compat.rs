#![forbid(unsafe_code)]
//! Positive-domain beta-binomial arithmetic from SciPy 1.13.1.
//!
//! Sources: scipy/special/special/cephes/{gamma,beta,polevl}.h and
//! scipy/stats/_discrete_distns.py at tag v1.13.1. Preserve coefficients,
//! branch boundaries, and arithmetic order: algebraic rearrangement can
//! change which of two symmetric optima a bounded optimizer selects.
//!
//! Copyright (c) 2001-2002 Enthought, Inc. 2003-2024, SciPy Developers.
//! Cephes Gamma: Copyright 1984, 1987, 1989, 1992 Stephen L. Moshier.
//! Cephes Beta: Copyright 1984, 1987 Stephen L. Moshier.
//! See the distributed third-party SciPy license for redistribution terms.

// These literals intentionally preserve the upstream decimal coefficients.
#![allow(clippy::excessive_precision)]

use anyhow::{bail, Result};

const GAMMA_P: [f64; 7] = [
    1.60119522476751861407E-4,
    1.19135147006586384913E-3,
    1.04213797561761569935E-2,
    4.76367800457137231464E-2,
    2.07448227648435975150E-1,
    4.94214826801497100753E-1,
    9.99999999999999996796E-1,
];
const GAMMA_Q: [f64; 8] = [
    -2.31581873324120129819E-5,
    5.39605580493303397842E-4,
    -4.45641913851797240494E-3,
    1.18139785222060435552E-2,
    3.58236398605498653373E-2,
    -2.34591795718243348568E-1,
    7.14304917030273074085E-2,
    1.00000000000000000320E0,
];
const GAMMA_STIR: [f64; 5] = [
    7.87311395793093628397E-4,
    -2.29549961613378126380E-4,
    -2.68132617805781232825E-3,
    3.47222221605458667310E-3,
    8.33333333333482257126E-2,
];
const GAMMA_A: [f64; 5] = [
    8.11614167470508450300E-4,
    -5.95061904284301438324E-4,
    7.93650340457716943945E-4,
    -2.77777777730099687205E-3,
    8.33333333333331927722E-2,
];
const GAMMA_B: [f64; 6] = [
    -1.37825152569120859100E3,
    -3.88016315134637840924E4,
    -3.31612992738871184744E5,
    -1.16237097492762307383E6,
    -1.72173700820839662146E6,
    -8.53555664245765465627E5,
];
const GAMMA_C: [f64; 6] = [
    -3.51815701436523470549E2,
    -1.70642106651881159223E4,
    -2.20528590553854454839E5,
    -1.13933444367982507207E6,
    -2.53252307177582951285E6,
    -2.01889141433532773231E6,
];
const MAXGAM: f64 = 171.624376956302725;
// Retain the pinned Cephes literal on Rust versions without EULER_GAMMA.
#[allow(clippy::approx_constant)]
const CEPHES_EULER_GAMMA: f64 = 0.5772156649015329;

/// Reproduce the measured reference compiler's contraction policy. The pinned
/// manylinux SciPy 1.13.1 wheels (x86_64 and aarch64) evaluate Cephes operations
/// separately without FMA contraction, whereas the macOS arm64 reference
/// contracts these expressions. This is independent of the dataset and
/// preserves the original arithmetic on both target families.
#[inline]
fn cephes_mul_add(a: f64, b: f64, c: f64) -> f64 {
    #[cfg(target_os = "linux")]
    {
        a * b + c
    }
    #[cfg(not(target_os = "linux"))]
    {
        a.mul_add(b, c)
    }
}

#[inline(always)]
fn polevl<const N: usize>(x: f64, coefficients: &[f64; N]) -> f64 {
    let mut result = coefficients[0];
    for &coefficient in &coefficients[1..] {
        result = cephes_mul_add(result, x, coefficient);
    }
    result
}

#[inline(always)]
fn p1evl<const N: usize>(x: f64, coefficients: &[f64; N]) -> f64 {
    let mut result = x + coefficients[0];
    for &coefficient in &coefficients[1..] {
        result = cephes_mul_add(result, x, coefficient);
    }
    result
}

fn stirf(x: f64) -> f64 {
    if x >= MAXGAM {
        return f64::INFINITY;
    }
    let mut w = 1.0 / x;
    w = cephes_mul_add(w, polevl(w, &GAMMA_STIR), 1.0);
    let mut y = x.exp();
    if x > 143.01608 {
        let v = x.powf(0.5 * x - 0.25);
        y = v * (v / y);
    } else {
        y = x.powf(x - 0.5) / y;
    }
    2.50662827463100050242 * y * w
}

fn gamma_positive(mut x: f64) -> f64 {
    if !x.is_finite() {
        return x;
    }
    if x > 33.0 {
        return stirf(x);
    }
    let mut z = 1.0;
    while x >= 3.0 {
        x -= 1.0;
        z *= x;
    }
    while x < 2.0 {
        if x < 1e-9 {
            return z / (cephes_mul_add(CEPHES_EULER_GAMMA, x, 1.0) * x);
        }
        z /= x;
        x += 1.0;
    }
    if x == 2.0 {
        return z;
    }
    x -= 2.0;
    z * polevl(x, &GAMMA_P) / polevl(x, &GAMMA_Q)
}

fn lgamma_positive(mut x: f64) -> f64 {
    if !x.is_finite() {
        return x;
    }
    if x < 13.0 {
        let mut z = 1.0;
        let mut p = 0.0;
        let mut u = x;
        while u >= 3.0 {
            p -= 1.0;
            u = x + p;
            z *= u;
        }
        while u < 2.0 {
            if u == 0.0 {
                return f64::INFINITY;
            }
            z /= u;
            p += 1.0;
            u = x + p;
        }
        if u == 2.0 {
            return z.ln();
        }
        p -= 2.0;
        x += p;
        p = x * polevl(x, &GAMMA_B) / p1evl(x, &GAMMA_C);
        return z.ln() + p;
    }
    if x > 2.556348e305 {
        return f64::INFINITY;
    }
    let mut q = cephes_mul_add(x - 0.5, x.ln(), -x) + 0.91893853320467274178;
    if x > 1.0e8 {
        return q;
    }
    let p = 1.0 / (x * x);
    if x >= 1000.0 {
        q += ((7.9365079365079365079365e-4 * p - 2.7777777777777777777778e-3) * p
            + 0.0833333333333333333333)
            / x;
    } else {
        q += polevl(p, &GAMMA_A) / x;
    }
    q
}

// Preserve the upstream operand order rather than rewriting as +=.
#[allow(clippy::assign_op_pattern)]
pub(crate) fn betaln_positive(mut a: f64, mut b: f64) -> f64 {
    if a < b {
        std::mem::swap(&mut a, &mut b);
    }
    if a > 1e6 * b && a > 1e6 {
        let mut r = lgamma_positive(b);
        r -= b * a.ln();
        r += b * (1.0 - b) / (2.0 * a);
        r += b * (1.0 - b) * (1.0 - 2.0 * b) / (12.0 * a * a);
        r += -b * b * (1.0 - b) * (1.0 - b) / (12.0 * a * a * a);
        return r;
    }
    let mut y = a + b;
    if y > MAXGAM || a > MAXGAM || b > MAXGAM {
        y = lgamma_positive(y);
        y = lgamma_positive(b) - y;
        y = lgamma_positive(a) + y;
        return y;
    }
    y = gamma_positive(y);
    a = gamma_positive(a);
    b = gamma_positive(b);
    if y == 0.0 {
        return f64::INFINITY;
    }
    if (a.abs() - y.abs()).abs() > (b.abs() - y.abs()).abs() {
        y = b / y;
        y *= a;
    } else {
        y = a / y;
        y *= b;
    }
    y.abs().ln()
}

/// Exact bit-keyed single-entry cache for `lgamma(a + b)` / `gamma(a + b)` when
/// evaluating `betaln_positive(k + alpha, n - k + alpha)` across multiple `k`
/// sharing the same depth `n` and dispersion shape `alpha`.
///
/// Reuses the cached value only on exact IEEE-754 bit equality of `y = a + b`,
/// preserving 0-ULP bit-for-bit equivalence with `betaln_positive`.
#[derive(Clone, Copy, Default)]
pub(crate) struct BetalnSumCache {
    y_bits: u64,
    is_lgamma: bool,
    y_val: f64,
}

#[allow(clippy::assign_op_pattern)]
#[inline]
pub(crate) fn betaln_positive_cached(mut a: f64, mut b: f64, cache: &mut BetalnSumCache) -> f64 {
    if a < b {
        std::mem::swap(&mut a, &mut b);
    }
    if a > 1e6 * b && a > 1e6 {
        let mut r = lgamma_positive(b);
        r -= b * a.ln();
        r += b * (1.0 - b) / (2.0 * a);
        r += b * (1.0 - b) * (1.0 - 2.0 * b) / (12.0 * a * a);
        r += -b * b * (1.0 - b) * (1.0 - b) / (12.0 * a * a * a);
        return r;
    }
    let mut y = a + b;
    let y_bits = y.to_bits();
    if y > MAXGAM || a > MAXGAM || b > MAXGAM {
        let ly = if cache.is_lgamma && cache.y_bits == y_bits {
            cache.y_val
        } else {
            let v = lgamma_positive(y);
            cache.y_bits = y_bits;
            cache.is_lgamma = true;
            cache.y_val = v;
            v
        };
        let lb = lgamma_positive(b);
        let la = if a == b { lb } else { lgamma_positive(a) };
        y = lb - ly;
        y = la + y;
        return y;
    }
    let gy = if !cache.is_lgamma && cache.y_bits == y_bits && y_bits != 0 {
        cache.y_val
    } else {
        let v = gamma_positive(y);
        cache.y_bits = y_bits;
        cache.is_lgamma = false;
        cache.y_val = v;
        v
    };
    let ga = gamma_positive(a);
    let gb = if a == b { ga } else { gamma_positive(b) };
    y = gy;
    a = ga;
    b = gb;
    if y == 0.0 {
        return f64::INFINITY;
    }
    if (a.abs() - y.abs()).abs() > (b.abs() - y.abs()).abs() {
        y = b / y;
        y *= a;
    } else {
        y = a / y;
        y *= b;
    }
    y.abs().ln()
}

/// Batched positive-domain primitive shared with Python inference. This keeps
/// special-function arithmetic independent of the installed SciPy release.
pub(crate) fn betaln_batch(left: &[f64], right: &[f64]) -> Result<Vec<f64>> {
    if left.len() != right.len() {
        bail!("betaln operands must have matching lengths");
    }
    left.iter()
        .zip(right)
        .map(|(&a, &b)| {
            if !a.is_finite() || !b.is_finite() || a <= 0.0 || b <= 0.0 {
                bail!("betaln operands must be finite and positive");
            }
            let value = betaln_positive(a, b);
            if !value.is_finite() {
                bail!("betaln result exceeds the supported finite range");
            }
            Ok(value)
        })
        .collect()
}

/// NumPy 1.26.4 contiguous float64 pairwise reduction (128-value blocks).
/// Source: numpy/core/src/umath/loops_utils.h.src; see NUMPY-LICENSE.txt.
pub(crate) fn numpy_sum(values: &[f64]) -> f64 {
    let n = values.len();
    if n < 8 {
        return values.iter().fold(-0.0, |sum, &value| sum + value);
    }
    if n <= 128 {
        let mut lanes = [0.0; 8];
        lanes.copy_from_slice(&values[..8]);
        let end = n - n % 8;
        for block in values[8..end].as_chunks::<8>().0 {
            for (lane, &value) in lanes.iter_mut().zip(block) {
                *lane += value;
            }
        }
        let mut result = ((lanes[0] + lanes[1]) + (lanes[2] + lanes[3]))
            + ((lanes[4] + lanes[5]) + (lanes[6] + lanes[7]));
        for &value in &values[end..] {
            result += value;
        }
        return result;
    }
    let mut middle = n / 2;
    middle -= middle % 8;
    numpy_sum(&values[..middle]) + numpy_sum(&values[middle..])
}

// Gamma subtraction loses low bits as the concentration or the depth grows.
// Below this limit keep the archived arithmetic, including its rounding order.
pub(crate) const STABLE_LIMIT: f64 = 65536.0;
pub(crate) const WIDE_DEPTH: f64 = u16::MAX as f64;

/// log Γ(x + 1) − x log(x) + x, with the removable singularity at zero filled in.
fn factorial_remainder(x: f64) -> f64 {
    if x == 0.0 {
        return 0.0;
    }
    if x < 16.0 {
        return lgamma_positive(x + 1.0) - x * x.ln() + x;
    }
    let t = 1.0 / x;
    let u = t * t;
    0.5 * (std::f64::consts::TAU.ln() + x.ln())
        + t * (1.0 / 12.0 + u * (-1.0 / 360.0 + u * (1.0 / 1260.0 - u / 1680.0)))
}

/// x log(x / expected) − x + expected. Compute the small residual separately
/// so rounding a large expected count cannot swamp a near-zero deviance.
fn deviance(x: f64, expected: f64, residual: f64) -> f64 {
    if x == 0.0 {
        return expected;
    }
    if residual.abs() < 0.125 * x {
        let v = (residual / x) / (2.0 - residual / x);
        let mut sum = residual * v;
        let mut term = x * v;
        for i in 1..=7 {
            term *= v * v;
            sum += term * (2.0 / (2 * i + 1) as f64);
        }
        sum
    } else {
        x * (x.ln() - expected.ln()) - residual
    }
}

/// Factor the beta-binomial into binomial masses at the posterior mean p.
/// For B(x,y) = Bin(x; x+y,p), the mass is B(k,f) B(a,b) / B(a+k,b+f)
/// times (1+n/(a+b)) / ((1+k/a)(1+f/b)). The posterior deviance vanishes.
/// This avoids both large log-beta differences and a loop over sequencing depth.
fn stable_mass(k: f64, n: f64, a: f64, b: f64) -> f64 {
    let f = n - k;
    // If the sum overflows, the finite-depth distribution is already at
    // its binomial limit. A common rescaling preserves the mean.
    if !(a + b).is_finite() {
        return stable_mass(k, n, a * 0.5, b * 0.5);
    }
    let m = a + b;
    let total = m + n;
    let p = (a + k) / total;
    let q = (b + f) / total;
    let delta = k * (b / total) - f * (a / total);
    let mode = |x, y| factorial_remainder(x + y) - factorial_remainder(x) - factorial_remainder(y);
    let data = mode(k, f) - deviance(k, n * p, delta) - deviance(f, n * q, -delta);
    let prior = mode(a, b)
        - deviance(a, (m / total) * (a + k), -delta)
        - deviance(b, (m / total) * (b + f), delta);
    let log_increment = |x: f64, y: f64| {
        let r = x / y;
        if r.is_finite() {
            r.ln_1p()
        } else {
            x.ln() - y.ln()
        }
    };
    let ratio = log_increment(n, m) - log_increment(k, a) - log_increment(f, b);
    data + prior - mode(a + k, b + f) + ratio
}

/// Precompute the shape-independent combinatorial log term for wide counts.
#[inline]
pub(crate) fn betabinom_combiln_wide(k: u32, n: u32) -> f64 {
    if k > n || n == 0 || f64::from(n) >= WIDE_DEPTH {
        return 0.0;
    }
    let k = f64::from(k);
    let n = f64::from(n);
    -(n + 1.0).ln() - betaln_positive(n - k + 1.0, k + 1.0)
}

/// Precompute both array (`scalar = false`) and scalar (`scalar = true`)
/// combinatorial log terms for OriginalCsv from a single `betaln_positive` call.
#[inline]
pub(crate) fn betabinom_combiln_csv_both(k: u32, n: u32) -> (f64, f64) {
    if k > n || f64::from(n) >= WIDE_DEPTH {
        return (0.0, 0.0);
    }
    let k = f64::from(k);
    let n = f64::from(n);
    let log_depth = ((n + 1.0) as f32).ln();
    let combinatorial_beta = betaln_positive(n - k + 1.0, k + 1.0);
    let array = f64::from(-log_depth - combinatorial_beta as f32);
    let scalar = -f64::from(log_depth) - combinatorial_beta;
    (array, scalar)
}

/// Precompute the shape-independent combinatorial log term for OriginalCsv counts.
#[inline]
pub(crate) fn betabinom_combiln_csv(k: u32, n: u32, scalar_observation: bool) -> f64 {
    if k > n || f64::from(n) >= WIDE_DEPTH {
        return 0.0;
    }
    let k = f64::from(k);
    let n = f64::from(n);
    let log_depth = ((n + 1.0) as f32).ln();
    let combinatorial_beta = betaln_positive(n - k + 1.0, k + 1.0);
    if scalar_observation {
        -f64::from(log_depth) - combinatorial_beta
    } else {
        f64::from(-log_depth - combinatorial_beta as f32)
    }
}

/// Evaluate beta-binomial log-PMF reusing precomputed `combiln` and `betaln(alpha, beta)`.
/// Bit-for-bit identical (0 ULP) to `betabinom_logpmf` (`wide_zero_n = true`) and
/// `betabinom_logpmf_csv` (`wide_zero_n = false`).
#[inline]
pub(crate) fn betabinom_logpmf_precomp(
    k: u32,
    n: u32,
    alpha: f64,
    beta: f64,
    combiln: f64,
    betaln_ab: f64,
    wide_zero_n: bool,
) -> Result<f64> {
    if !alpha.is_finite() || !beta.is_finite() || alpha <= 0.0 || beta <= 0.0 {
        bail!("beta-binomial shape parameters must be finite and positive");
    }
    if k > n {
        return Ok(f64::NEG_INFINITY);
    }
    if wide_zero_n && n == 0 {
        return Ok(0.0);
    }
    let k = f64::from(k);
    let n = f64::from(n);
    if alpha + beta >= STABLE_LIMIT || n >= WIDE_DEPTH {
        return Ok(stable_mass(k, n, alpha, beta));
    }
    Ok(combiln + betaln_positive(k + alpha, n - k + beta) - betaln_ab)
}

/// Evaluate beta-binomial log-PMF for validated finite positive `(alpha, beta)` using
/// precomputed `combiln`, `betaln_ab`, and a `BetalnSumCache`. Bit-for-bit identical
/// (0 ULP) to `betabinom_logpmf` / `betabinom_logpmf_csv`.
#[inline]
pub(crate) fn betabinom_logpmf_precomp_cached(
    k: u32,
    n: u32,
    alpha: f64,
    beta: f64,
    combiln: f64,
    betaln_ab: f64,
    wide_zero_n: bool,
    cache: &mut BetalnSumCache,
) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if wide_zero_n && n == 0 {
        return 0.0;
    }
    let k = f64::from(k);
    let n = f64::from(n);
    if alpha + beta >= STABLE_LIMIT || n >= WIDE_DEPTH {
        return stable_mass(k, n, alpha, beta);
    }
    combiln + betaln_positive_cached(k + alpha, n - k + beta, cache) - betaln_ab
}

/// SciPy-compatible beta-binomial log PMF for wide counts.
pub(crate) fn betabinom_logpmf(k: u32, n: u32, alpha: f64, beta: f64) -> Result<f64> {
    if !alpha.is_finite() || !beta.is_finite() || alpha <= 0.0 || beta <= 0.0 {
        bail!("beta-binomial shape parameters must be finite and positive");
    }
    if k > n {
        return Ok(f64::NEG_INFINITY);
    }
    if n == 0 {
        return Ok(0.0);
    }
    let k = f64::from(k);
    let n = f64::from(n);
    if alpha + beta >= STABLE_LIMIT || n >= WIDE_DEPTH {
        return Ok(stable_mass(k, n, alpha, beta));
    }
    let combiln = -(n + 1.0).ln() - betaln_positive(n - k + 1.0, k + 1.0);
    Ok(combiln + betaln_positive(k + alpha, n - k + beta) - betaln_positive(alpha, beta))
}

/// Numeric dispatch used by the archived UInt16 CSV reader in SciPy 1.13.1.
///
/// Array counts select float32 for floor/log and the combinatorial beta term.
/// Scalar observations promote k to signed integer before floor, so only the
/// log(n+1) term is float32. Shape-dependent terms remain float64 in both cases.
/// Count storage stays wide; callers select this path only for a whole input
/// whose adjusted counts and n+1 are representable without UInt16 overflow.
pub(crate) fn betabinom_logpmf_csv(
    k: u32,
    n: u32,
    alpha: f64,
    beta: f64,
    scalar_observation: bool,
) -> Result<f64> {
    if !alpha.is_finite() || !beta.is_finite() || alpha <= 0.0 || beta <= 0.0 {
        bail!("beta-binomial shape parameters must be finite and positive");
    }
    if k > n {
        return Ok(f64::NEG_INFINITY);
    }
    let k = f64::from(k);
    let n = f64::from(n);
    if alpha + beta >= STABLE_LIMIT || n >= WIDE_DEPTH {
        return Ok(stable_mass(k, n, alpha, beta));
    }
    let log_depth = ((n + 1.0) as f32).ln();
    let combinatorial_beta = betaln_positive(n - k + 1.0, k + 1.0);
    let combiln = if scalar_observation {
        -f64::from(log_depth) - combinatorial_beta
    } else {
        f64::from(-log_depth - combinatorial_beta as f32)
    };
    Ok(combiln + betaln_positive(k + alpha, n - k + beta) - betaln_positive(alpha, beta))
}

/// Continuous pseudo-counts in capture-offset inference use the same kernel.
pub(crate) fn betabinom_logpmf_cont(k: f64, n: f64, alpha: f64, beta: f64) -> Result<f64> {
    if !alpha.is_finite() || !beta.is_finite() || alpha <= 0.0 || beta <= 0.0 {
        bail!("beta-binomial shape parameters must be finite and positive");
    }
    if !k.is_finite() || !n.is_finite() || k < 0.0 || k > n {
        return Ok(f64::NEG_INFINITY);
    }
    if n == 0.0 {
        return Ok(0.0);
    }
    if alpha + beta >= STABLE_LIMIT || n >= WIDE_DEPTH {
        return Ok(stable_mass(k, n, alpha, beta));
    }
    let combiln = -(n + 1.0).ln() - betaln_positive(n - k + 1.0, k + 1.0);
    Ok(combiln + betaln_positive(k + alpha, n - k + beta) - betaln_positive(alpha, beta))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(actual: f64, expected: f64) {
        assert!((actual - expected).abs() <= 5e-14 * expected.abs().max(1.0));
    }

    #[test]
    fn scipy_1131_original_csv_scalar_and_array_dispatch() {
        // Independently measured from the untouched UInt16 input path in
        // NumPy 1.26.4 / SciPy 1.13.1 on both Linux manylinux (no FMA) and
        // macOS arm64 (FMA), not rounded wide-kernel expectations.
        let cases = if cfg!(target_os = "linux") {
            [
                (0, 10, -5.8465224200188715, -5.8465224833716256),
                (4, 10, -1.6725316728504964, -1.6725316159166894),
                (100, 200, -3.8688931555174086, -3.8688917017021787),
                (1000, 2000, -6.104445073875123, -6.104395820466035),
                (65530, 65534, -120.11274213265426, -120.11274131227549),
            ]
        } else {
            [
                (0, 10, -5.8465224200188715, -5.8465224833716256),
                (4, 10, -1.6725316728504964, -1.6725316159166894),
                (100, 200, -3.8688931555174086, -3.8688917017021787),
                (1000, 2000, -6.104445073873304, -6.1043958204642159),
                (65530, 65534, -120.11274213277068, -120.1127413123919),
            ]
        };
        let shape = 0.5 * (1.0 - 0.03) / 0.03;
        for (k, n, array, scalar) in cases {
            for (is_scalar, expected) in [(false, array), (true, scalar)] {
                let actual = betabinom_logpmf_csv(k, n, shape, shape, is_scalar).unwrap();
                assert!(
                    (actual - expected).abs() < 1e-10,
                    "k={k}, n={n}, scalar={is_scalar}: {actual} != {expected}"
                );
            }
        }
    }

    #[test]
    fn scipy_1131_gamma_and_loggamma_branches() {
        // Generated with scipy.special.gamma/gammaln in SciPy 1.13.1.
        for (x, gamma, lgamma) in [
            (1e-12, 999999999999.4226, 27.63102111592797),
            (0.1, 9.513507698668732, 2.252712651734206),
            (2.5, 1.329340388179137, 0.2846828704729192),
            (13.0, 479001600.0, 19.98721449566189),
            (33.01, 2.724528906472356e35, 81.59277378960284),
            (143.02, 2.976421070788908e245, 565.2240693793439),
            (171.0, 7.257415615308e306, 706.5730622457875),
        ] {
            close(gamma_positive(x), gamma);
            close(lgamma_positive(x), lgamma);
        }
        close(lgamma_positive(1000.0), 5905.220423209181);
        close(lgamma_positive(1e8), 1742068066.1038349);
    }

    #[test]
    fn scipy_1131_beta_branches() {
        for (a, b, expected) in [
            (0.1, 0.2, 2.680978479346915),
            (30.0, 40.0, -48.30174909591612),
            (80.0, 100.0, -124.629853209889),
            (1e8, 0.2, -2.160072325559689),
            (1e-8, 10.0, 18.42068071566268),
            (500.0, 500.0, -694.988722485713),
        ] {
            close(betaln_positive(a, b), expected);
            close(betaln_positive(b, a), expected);
        }
    }

    #[test]
    fn numpy_1264_reduction_boundaries() {
        // Independently generated np.sum(float64) references, including cancellation.
        for (n, expected) in [
            (7, 1e16),
            (8, 0.0),
            (16, 1e16),
            (127, 1.0000000000000004e16),
            (128, 0.0),
            (129, 0.0),
            (256, 1e16),
            (502, 1.0000000000000004e16),
            (513, 0.0),
        ] {
            let values: Vec<_> = (0..n)
                .map(|i| match i % 3 {
                    0 => 1e16,
                    1 => -1e16,
                    _ => 1.0,
                })
                .collect();
            assert_eq!(numpy_sum(&values), expected);
        }
    }

    #[test]
    fn real_probe_components() {
        let a = 8.977092566062371;
        let b = 5.5481483259805575;
        let x = 8.0 + a;
        let y = 4.0 + b;
        eprintln!(
            "betaln={:?}, {:?}, {:?}; gamma={:?}, {:?}, {:?}; numerator shapes={:?},{:?}",
            betaln_positive(5.0, 9.0),
            betaln_positive(x, y),
            betaln_positive(a, b),
            gamma_positive(x),
            gamma_positive(y),
            gamma_positive(x + y),
            x,
            y
        );
        // Independently measured SciPy 1.13.1 values in both reference builds.
        let expected = if cfg!(target_os = "linux") {
            (19621650968466.156, 132624.78469324368)
        } else {
            (19621650968466.152, 132624.78469324365)
        };
        assert_eq!(gamma_positive(x), expected.0);
        assert_eq!(gamma_positive(y), expected.1);
        close(betaln_positive(x, y), -17.307163194505247);
    }

    #[test]
    fn scipy_1131_beta_binomial_expression() {
        for (k, n, a, b, expected) in [
            (0, 10, 0.1, 0.2, -0.656035869515514),
            (5, 10, 1.0, 1.0, -2.3978952727983707),
            (100, 200, 50.0, 50.0, -3.4271728015926755),
            (3, 12, 0.0001, 0.5, -10.168874588765625),
        ] {
            close(betabinom_logpmf(k, n, a, b).unwrap(), expected);
        }
    }

    #[test]
    fn large_shapes_preserve_a_finite_probability_ratio() {
        // Exact integer products evaluated with 60 decimal digits. The
        // historical three-beta expression gives -9.134989546611905.
        close(
            betabinom_logpmf(12, 50, 1e7, 1e7).unwrap(),
            -9.134989536439806,
        );
        for shape in [1e18, 1e300, 1e308] {
            let log_mass = betabinom_logpmf(11, 18, shape, shape).unwrap();
            close(log_mass, (31824.0_f64 / 262144.0).ln());
            close(log_mass, betabinom_logpmf(7, 18, shape, shape).unwrap());
            close(
                log_mass,
                betabinom_logpmf_csv(11, 18, shape, shape, true).unwrap(),
            );
        }
        assert!(betabinom_logpmf(55, 100, 1e-308, 1e6).unwrap().is_finite());
    }

    #[test]
    fn beta_binomial_support_and_parameter_validation() {
        assert_eq!(betabinom_logpmf(0, 0, 1.0, 2.0).unwrap(), 0.0);
        assert_eq!(betabinom_logpmf(2, 1, 1.0, 2.0).unwrap(), f64::NEG_INFINITY);
        for shape in [0.0, -1.0, f64::INFINITY, f64::NAN] {
            assert!(betabinom_logpmf(0, 1, shape, 1.0).is_err());
            assert!(betabinom_logpmf(0, 1, 1.0, shape).is_err());
        }
    }

    #[test]
    fn precomp_and_cached_betabinom_are_bit_identical() {
        let depths = [0u32, 1, 10, 50, 200, 1000, 65534, 65535, 100_000];
        let rhos = [1e-10, 1e-5, 0.001, 0.03, 0.25, 0.9, 1.0 - 1e-10];
        for &rho in &rhos {
            let alpha = 0.5 * (1.0 - rho) / rho;
            let betaln_aa = if alpha + alpha < STABLE_LIMIT {
                betaln_positive(alpha, alpha)
            } else {
                0.0
            };
            let mut cache = BetalnSumCache::default();
            for &n in &depths {
                let ks: Vec<u32> = if n <= 10 {
                    (0..=n).collect()
                } else {
                    vec![0, 1, n / 4, n / 2, n / 2 + 1, n - 1, n]
                };
                for k in ks {
                    let ref_wide = betabinom_logpmf(k, n, alpha, alpha).unwrap();
                    let cw = betabinom_combiln_wide(k, n);
                    let got_wide =
                        betabinom_logpmf_precomp(k, n, alpha, alpha, cw, betaln_aa, true).unwrap();
                    let got_wide_c = betabinom_logpmf_precomp_cached(
                        k, n, alpha, alpha, cw, betaln_aa, true, &mut cache,
                    );
                    assert_eq!(got_wide.to_bits(), ref_wide.to_bits());
                    assert_eq!(got_wide_c.to_bits(), ref_wide.to_bits());

                    let (c_arr, c_scl) = betabinom_combiln_csv_both(k, n);
                    assert_eq!(
                        c_arr.to_bits(),
                        betabinom_combiln_csv(k, n, false).to_bits()
                    );
                    assert_eq!(c_scl.to_bits(), betabinom_combiln_csv(k, n, true).to_bits());
                    for (scalar, c_csv) in [(false, c_arr), (true, c_scl)] {
                        let ref_csv = betabinom_logpmf_csv(k, n, alpha, alpha, scalar).unwrap();
                        let got_csv =
                            betabinom_logpmf_precomp(k, n, alpha, alpha, c_csv, betaln_aa, false)
                                .unwrap();
                        let got_csv_c = betabinom_logpmf_precomp_cached(
                            k, n, alpha, alpha, c_csv, betaln_aa, false, &mut cache,
                        );
                        assert_eq!(got_csv.to_bits(), ref_csv.to_bits());
                        assert_eq!(got_csv_c.to_bits(), ref_csv.to_bits());
                    }
                }
            }
        }
    }
}
