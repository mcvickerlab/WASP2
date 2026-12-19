//! Research-only alternative for the ordinary (no capture offsets) linear fit.
//! Bound logits at the observed depth endpoints. This keeps the entire fitted
//! line inside the historical fitting interval without clipping at prediction.
use super::{
    nelder_mead_2d, numpy_sum, optimize_dispersion, scipy_bounded_minimize, DispersionParameters,
    NumericPolicy,
};
use anyhow::{ensure, Result};
use std::collections::BTreeMap;

const BOUND: f64 = 10.0;

pub(super) fn optimize_dispersion_linear(
    k: &[u32],
    n: &[u32],
    raw: &[u32],
    policy: NumericPolicy,
) -> Result<(f64, f64, f64, f64)> {
    ensure!(
        !k.is_empty() && k.len() == n.len() && n.len() == raw.len(),
        "invalid linear input lengths"
    );
    let offset = f64::from(n[0]) - f64::from(raw[0]);
    ensure!(
        offset >= 0.0
            && n.iter()
                .zip(raw)
                .all(|(&a, &b)| f64::from(a) - f64::from(b) == offset),
        "linear fit requires a consistent pseudocount offset"
    );
    let lo = f64::from(*n.iter().min().unwrap());
    let hi = f64::from(*n.iter().max().unwrap());
    let center = (hi + lo) * 0.5;
    let scale = (hi - lo) * 0.5;
    // Optimize in centered, half-range-scaled coordinates. Convert back for
    // the existing fit table. Score the returned parameters, including rounding.
    let params = |ends: [f64; 2]| {
        let mid = 0.5 * (ends[0] + ends[1]);
        let slope = if scale > 0.0 {
            0.5 * (ends[1] - ends[0]) / scale
        } else {
            0.0
        };
        DispersionParameters::Linear {
            d1: mid - center * slope,
            d2: slope,
            depth_center: -offset,
            depth_scale: 1.0,
        }
    };
    // An exact sufficient histogram for a common balanced null. No loss of
    // multiplicities and a stable iteration order for permuted observations.
    let mut bins = BTreeMap::new();
    for ((&x, &depth), &actual) in k.iter().zip(n).zip(raw) {
        ensure!(x <= depth, "REF count exceeds depth");
        *bins
            .entry((actual, depth, x.min(depth - x)))
            .or_insert(0usize) += 1;
    }
    let bins: Vec<_> = bins.into_iter().collect();
    let score = |ends: [f64; 2]| {
        if !ends.iter().all(|x| x.is_finite() && x.abs() <= BOUND) {
            return f64::INFINITY;
        }
        let p = params(ends);
        let mut terms = Vec::with_capacity(bins.len());
        for &((depth, total, x), count) in &bins {
            let rho = p.rho_at_depth(depth);
            let alpha = 0.5 * (1.0 - rho) / rho;
            let Ok(ll) = policy.logpmf(x, total, alpha, alpha, false) else {
                return f64::INFINITY;
            };
            if !ll.is_finite() {
                return f64::INFINITY;
            }
            terms.push(-(count as f64) * ll);
        }
        numpy_sum(&terms)
    };
    let to_logit = |r: f64| ((r / (1.0 - r)).ln()).clamp(-BOUND, BOUND);
    let start = to_logit(optimize_dispersion(k, n, policy)?);
    let mut best = [start; 2];
    let mut value = score(best);
    let mut consider = |candidate: [f64; 2]| {
        let candidate_value = score(candidate);
        if candidate_value < value {
            best = candidate;
            value = candidate_value;
        }
    };
    // Keep both feasible constant references and refine the one-dimensional
    // solution. A failed slope search can never replace a better flat fit.
    if hi <= u16::MAX as f64 {
        let centered = to_logit(optimize_dispersion(k, n, NumericPolicy::Centered)?);
        consider([centered; 2]);
    }
    for x in [
        -BOUND,
        BOUND,
        scipy_bounded_minimize(|x| score([x; 2]), -BOUND, BOUND, 1e-7, 160)?,
    ] {
        consider([x; 2]);
    }
    if scale > 0.0 {
        // Nelder-Mead's relative simplex step is poorly scaled at zero.
        // Translate each start to [1,1] and use a 0.5-logit initial step.
        let base = start.clamp(-9.0, 9.0);
        for init in [
            [base, base],
            [base - 0.8, base + 0.8],
            [base + 0.8, base - 0.8],
        ] {
            let map = |x: [f64; 2]| {
                std::array::from_fn(|i| {
                    init[i] + (x[i] - 1.0) * if init[i] > 0.0 { -10.0 } else { 10.0 }
                })
            };
            let y = nelder_mead_2d(|x| score(map(x)), [1.0; 2], 1e-6, 500)?;
            consider(map(y.into()));
        }
        // A constrained optimum may live on an edge or at a corner.
        for side in [-BOUND, BOUND] {
            for i in 0..2 {
                let edge = |x| if i == 0 { [side, x] } else { [x, side] };
                let x = scipy_bounded_minimize(|x| score(edge(x)), -BOUND, BOUND, 1e-7, 160)?;
                consider(edge(x));
                consider(edge(-side));
            }
        }
    }
    ensure!(value.is_finite(), "nonfinite linear objective");
    let DispersionParameters::Linear {
        d1,
        d2,
        depth_center,
        depth_scale,
    } = params(best)
    else {
        unreachable!()
    };
    Ok((d1, d2, depth_center, depth_scale))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn fitted(k: &[u32], n: &[u32]) -> DispersionParameters {
        let raw: Vec<_> = n.iter().map(|x| x - 2).collect();
        let (d1, d2, depth_center, depth_scale) =
            optimize_dispersion_linear(k, n, &raw, NumericPolicy::OriginalCsv).unwrap();
        DispersionParameters::Linear {
            d1,
            d2,
            depth_center,
            depth_scale,
        }
    }
    #[test]
    fn handles_depth_ties_and_invalid_inputs() {
        let p = fitted(&[1, 9, 6, 4], &[10; 4]);
        assert_eq!(p.linear_params().unwrap().1, 0.);
        assert!(optimize_dispersion_linear(&[], &[], &[], NumericPolicy::Wide).is_err());
        assert!(
            optimize_dispersion_linear(&[4, 5], &[6, 7], &[4, 4], NumericPolicy::Wide).is_err()
        );
    }
    #[test]
    fn solver_preserves_symmetric_null_and_dominates_constant() {
        for sign in [false, true] {
            let n = [12, 12, 12, 12, 102, 102, 102, 102, 502, 502, 502, 502];
            let k = if sign {
                [1, 4, 11, 8, 41, 65, 61, 37, 248, 274, 254, 228]
            } else {
                [5, 7, 5, 7, 47, 69, 55, 33, 350, 151, 152, 351]
            };
            let p = fitted(&k, &n);
            let other: Vec<_> = n.iter().zip(k).map(|(&t, x)| t - x).collect();
            let flipped = fitted(&other, &n);
            let mut rev = k;
            rev.reverse();
            let mut den = n;
            den.reverse();
            let reversed = fitted(&rev, &den);
            let ll = |fit: DispersionParameters| {
                n.iter()
                    .zip(k)
                    .map(|(&t, x)| {
                        let r = fit.rho_at_depth(t - 2);
                        let a = 0.5 * (1. - r) / r;
                        NumericPolicy::OriginalCsv
                            .logpmf(x, t, a, a, false)
                            .unwrap()
                    })
                    .sum::<f64>()
            };
            let constant = optimize_dispersion(&k, &n, NumericPolicy::OriginalCsv).unwrap();
            let r = constant.clamp(super::super::expit(-10.), super::super::expit(10.));
            assert!(ll(p) >= ll(DispersionParameters::Single { rho: r }) - 1e-7);
            assert!((ll(p) - ll(flipped)).abs() < 1e-6);
            assert!((ll(p) - ll(reversed)).abs() < 1e-6);
            assert_eq!(p.linear_params().unwrap().1 < 0., sign);
            for t in n {
                let r = p.rho_at_depth(t - 2);
                assert!(
                    (super::super::expit(-10.) - 1e-12..=super::super::expit(10.) + 1e-12)
                        .contains(&r)
                );
            }
        }
    }
}
