//! Research-only alternative for the ordinary (no capture offsets) linear fit.
//! Bound logits at the observed depth endpoints. This keeps the entire fitted
//! line inside the historical fitting interval without clipping at prediction.
use super::{
    betaln_positive, nelder_mead_2d, numpy_sum, optimize_dispersion, scipy_bounded_minimize,
    BetalnSumCache, DispersionParameters, NumericPolicy, STABLE_LIMIT, WIDE_DEPTH,
};
use anyhow::{ensure, Result};
use rayon::prelude::*;
use rustc_hash::FxHashMap;

const BOUND: f64 = 10.0;

#[derive(Clone, Copy)]
struct LinearBin {
    x: u32,
    total: u32,
    combiln: f64,
    neg_count: f64,
}

#[derive(Clone, Copy)]
struct DepthGroup {
    actual: u32,
    total: u32,
    start: usize,
    end: usize,
}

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
    let mut bin_counts: FxHashMap<(u32, u32, u32), usize> =
        FxHashMap::with_capacity_and_hasher(k.len().min(16_384), Default::default());
    for ((&x, &depth), &actual) in k.iter().zip(n).zip(raw) {
        ensure!(x <= depth, "REF count exceeds depth");
        *bin_counts
            .entry((actual, depth, x.min(depth - x)))
            .or_insert(0usize) += 1;
    }
    let mut sorted_entries: Vec<((u32, u32, u32), usize)> = bin_counts.into_iter().collect();
    sorted_entries.sort_unstable_by_key(|&(key, _)| key);

    let bins: Vec<LinearBin> = if sorted_entries.len() >= 1024 {
        sorted_entries
            .par_iter()
            .map(|&((_, total, x), count)| LinearBin {
                x,
                total,
                combiln: policy.combiln(x, total, false),
                neg_count: -(count as f64),
            })
            .collect()
    } else {
        sorted_entries
            .iter()
            .map(|&((_, total, x), count)| LinearBin {
                x,
                total,
                combiln: policy.combiln(x, total, false),
                neg_count: -(count as f64),
            })
            .collect()
    };

    let mut groups: Vec<DepthGroup> = Vec::new();
    let mut g_start = 0usize;
    while g_start < sorted_entries.len() {
        let (actual, total, _) = sorted_entries[g_start].0;
        let mut g_end = g_start + 1;
        while g_end < sorted_entries.len()
            && sorted_entries[g_end].0 .0 == actual
            && sorted_entries[g_end].0 .1 == total
        {
            g_end += 1;
        }
        groups.push(DepthGroup {
            actual,
            total,
            start: g_start,
            end: g_end,
        });
        g_start = g_end;
    }

    let score_into = |ends: [f64; 2], terms: &mut Vec<f64>| {
        if !ends.iter().all(|x| x.is_finite() && x.abs() <= BOUND) {
            return f64::INFINITY;
        }
        let p = params(ends);
        terms.clear();
        let mut last_rho_bits = u64::MAX;
        let mut last_alpha = 0.0_f64;
        let mut last_betaln_aa = 0.0_f64;
        let mut last_has_betaln = false;
        for &group in &groups {
            let rho = p.rho_at_depth(group.actual);
            let rho_bits = rho.to_bits();
            let (alpha, betaln_aa) = if rho_bits == last_rho_bits {
                let bl = if last_alpha + last_alpha < STABLE_LIMIT
                    && f64::from(group.total) < WIDE_DEPTH
                {
                    if !last_has_betaln {
                        last_betaln_aa = betaln_positive(last_alpha, last_alpha);
                        last_has_betaln = true;
                    }
                    last_betaln_aa
                } else {
                    0.0
                };
                (last_alpha, bl)
            } else {
                let alpha = 0.5 * (1.0 - rho) / rho;
                if !alpha.is_finite() || alpha <= 0.0 {
                    return f64::INFINITY;
                }
                last_rho_bits = rho_bits;
                last_alpha = alpha;
                if alpha + alpha < STABLE_LIMIT && f64::from(group.total) < WIDE_DEPTH {
                    last_betaln_aa = betaln_positive(alpha, alpha);
                    last_has_betaln = true;
                    (alpha, last_betaln_aa)
                } else {
                    last_has_betaln = false;
                    (alpha, 0.0)
                }
            };
            let mut cache = BetalnSumCache::default();
            for bin in &bins[group.start..group.end] {
                let ll = policy.logpmf_precomp_cached(
                    bin.x,
                    bin.total,
                    alpha,
                    alpha,
                    bin.combiln,
                    betaln_aa,
                    &mut cache,
                );
                if !ll.is_finite() {
                    return f64::INFINITY;
                }
                terms.push(bin.neg_count * ll);
            }
        }
        numpy_sum(terms)
    };

    let to_logit = |r: f64| ((r / (1.0 - r)).ln()).clamp(-BOUND, BOUND);
    let (start_res, centered_res) = if hi <= u16::MAX as f64 {
        let (a, b) = rayon::join(
            || optimize_dispersion(k, n, policy),
            || optimize_dispersion(k, n, NumericPolicy::Centered),
        );
        (a, Some(b))
    } else {
        (optimize_dispersion(k, n, policy), None)
    };
    let start = to_logit(start_res?);
    let mut terms = Vec::with_capacity(bins.len());
    let mut best = [start; 2];
    let mut value = score_into(best, &mut terms);
    let mut consider = |candidate: [f64; 2], candidate_value: f64| {
        if candidate_value < value {
            best = candidate;
            value = candidate_value;
        }
    };
    // Keep both feasible constant references and refine the one-dimensional
    // solution. A failed slope search can never replace a better flat fit.
    if let Some(centered_res) = centered_res {
        let centered = to_logit(centered_res?);
        let cand = [centered; 2];
        let v = score_into(cand, &mut terms);
        consider(cand, v);
    }
    for x in [-BOUND, BOUND] {
        let cand = [x; 2];
        let v = score_into(cand, &mut terms);
        consider(cand, v);
    }
    if scale > 0.0 {
        // Nelder-Mead's relative simplex step is poorly scaled at zero.
        // Translate each start to [1,1] and use a 0.5-logit initial step.
        // All 1D flat, 3 Nelder-Mead starts, and 4 edge searches are independent;
        // run them in parallel and reduce candidates in exact deterministic order.
        let base = start.clamp(-9.0, 9.0);
        #[derive(Clone, Copy)]
        enum SearchTask {
            Flat,
            Simplex([f64; 2]),
            Edge { side: f64, axis: usize },
        }
        let tasks = [
            SearchTask::Flat,
            SearchTask::Simplex([base, base]),
            SearchTask::Simplex([base - 0.8, base + 0.8]),
            SearchTask::Simplex([base + 0.8, base - 0.8]),
            SearchTask::Edge {
                side: -BOUND,
                axis: 0,
            },
            SearchTask::Edge {
                side: -BOUND,
                axis: 1,
            },
            SearchTask::Edge {
                side: BOUND,
                axis: 0,
            },
            SearchTask::Edge {
                side: BOUND,
                axis: 1,
            },
        ];
        let task_candidates: Vec<(([f64; 2], f64), Option<([f64; 2], f64)>)> = tasks
            .into_par_iter()
            .map(
                |task| -> Result<(([f64; 2], f64), Option<([f64; 2], f64)>)> {
                    let mut local_terms = Vec::with_capacity(bins.len());
                    match task {
                        SearchTask::Flat => {
                            let x = scipy_bounded_minimize(
                                |x| score_into([x; 2], &mut local_terms),
                                -BOUND,
                                BOUND,
                                1e-7,
                                160,
                            )?;
                            let cand = [x; 2];
                            let v = score_into(cand, &mut local_terms);
                            Ok(((cand, v), None))
                        }
                        SearchTask::Simplex(init) => {
                            let map = |x: [f64; 2]| {
                                std::array::from_fn(|i| {
                                    init[i]
                                        + (x[i] - 1.0) * if init[i] > 0.0 { -10.0 } else { 10.0 }
                                })
                            };
                            let y = nelder_mead_2d(
                                |x| score_into(map(x), &mut local_terms),
                                [1.0; 2],
                                1e-6,
                                500,
                            )?;
                            let cand = map(y.into());
                            let v = score_into(cand, &mut local_terms);
                            Ok(((cand, v), None))
                        }
                        SearchTask::Edge { side, axis } => {
                            let edge = |x| if axis == 0 { [side, x] } else { [x, side] };
                            let x = scipy_bounded_minimize(
                                |x| score_into(edge(x), &mut local_terms),
                                -BOUND,
                                BOUND,
                                1e-7,
                                160,
                            )?;
                            let c1 = edge(x);
                            let v1 = score_into(c1, &mut local_terms);
                            let c2 = edge(-side);
                            let v2 = score_into(c2, &mut local_terms);
                            Ok(((c1, v1), Some((c2, v2))))
                        }
                    }
                },
            )
            .collect::<Result<Vec<_>>>()?;

        for ((c1, v1), second) in task_candidates {
            consider(c1, v1);
            if let Some((c2, v2)) = second {
                consider(c2, v2);
            }
        }
    } else {
        let flat_opt =
            scipy_bounded_minimize(|x| score_into([x; 2], &mut terms), -BOUND, BOUND, 1e-7, 160)?;
        let cand = [flat_opt; 2];
        let v = score_into(cand, &mut terms);
        consider(cand, v);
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
