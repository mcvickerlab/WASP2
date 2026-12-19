#![forbid(unsafe_code)]
use crate::scipy_compat::{
    betabinom_logpmf, betabinom_logpmf_cont, betabinom_logpmf_csv, numpy_sum,
};
/// WASP2 Analysis Module - Beta-binomial Allelic Imbalance Detection
///
/// Rust implementation of the Python analysis stage (src/analysis/as_analysis.py)
/// Uses beta-binomial model to detect allelic imbalance in ASE data.
///
/// Performance target: 3-5x speedup over Python (2.7s → 0.5-0.9s)
use anyhow::{Context, Result};
#[cfg(feature = "research-linear")]
mod linear_fit;
#[cfg(feature = "research-linear")]
use linear_fit::optimize_dispersion_linear;
use rayon::prelude::*;
use statrs::distribution::{ChiSquared, ContinuousCDF, Normal};
use std::collections::{HashMap, HashSet};

// ============================================================================
// Data Structures
// ============================================================================

/// Allele count data for a single variant
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub struct VariantCounts {
    pub chrom: String,
    pub pos: u32,
    pub ref_allele: Option<String>,
    pub alt_allele: Option<String>,
    pub ref_count: u32,
    pub alt_count: u32,
    pub region: String,
    /// First allele of a complete phased biallelic heterozygote.
    pub gt: Option<u8>,
    /// Original GT token for validation diagnostics.
    pub raw_gt: Option<String>,
}

/// Deduplication key for matching Python's `df[keep_cols].drop_duplicates()`.
/// Includes `(ref_allele, alt_allele)` so co-localized SNV + indel observations at the
/// same 1-based `(chrom, pos)` inside a peak are never collapsed into a single row (`9D.1`).
#[derive(Hash, Eq, PartialEq)]
struct DedupeKey {
    chrom: String,
    pos: u32,
    ref_allele: Option<String>,
    alt_allele: Option<String>,
    region: String,
    ref_count: u32,
    alt_count: u32,
    n: u32,
    gt: Option<u8>, // Include GT when phased=true
}

/// Statistical results for a region
#[derive(Debug, Clone)]
pub struct ImbalanceResult {
    pub region: String,
    pub ref_count: u32,
    pub alt_count: u32,
    pub n: u32,
    pub snp_count: usize,
    pub null_ll: f64,  // Null model log-likelihood
    pub alt_ll: f64,   // Alternative model log-likelihood
    pub mu: f64,       // Estimated imbalance proportion
    pub lrt: f64,      // Likelihood ratio test statistic
    pub pval: f64,     // P-value
    pub fdr_pval: f64, // FDR-corrected p-value
}

/// Results and fitted nuisance parameters from one independent analysis table.
#[derive(Debug, Clone)]
pub struct AnalysisOutput {
    pub numeric_policy: NumericPolicy,
    pub results: Vec<ImbalanceResult>,
    pub rho: Option<f64>,
    pub linear_params: Option<(f64, f64)>,
    pub linear_depth_center: Option<f64>,
    pub linear_depth_scale: Option<f64>,
    pub n_observations: usize,
    pub effective_phased: bool,
}

/// Select the numerical input contract independently of count storage.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NumericPolicy {
    /// Default policy: use `Centered` for `Single` when all retained regions
    /// have positive adjusted counts and total adjusted depth <= 65,535;
    /// otherwise fall back cleanly to `Wide`.
    Auto,
    Centered,
    OriginalCsv,
    Wide,
}

impl NumericPolicy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "centered",
            Self::OriginalCsv => "original-csv",
            Self::Wide => "wide",
            Self::Centered => "centered",
        }
    }

    fn logpmf(self, k: u32, n: u32, alpha: f64, beta: f64, scalar: bool) -> Result<f64> {
        match self {
            Self::OriginalCsv => betabinom_logpmf_csv(k, n, alpha, beta, scalar),
            Self::Wide | Self::Centered | Self::Auto => betabinom_logpmf(k, n, alpha, beta),
        }
    }
}

impl std::str::FromStr for NumericPolicy {
    type Err = anyhow::Error;
    fn from_str(value: &str) -> Result<Self> {
        match value {
            "original-csv" => Ok(Self::OriginalCsv),
            "wide" => Ok(Self::Wide),
            "centered" => Ok(Self::Centered),
            _ => anyhow::bail!("numeric_policy must be 'original-csv', 'centered' or 'wide'"),
        }
    }
}

/// Configuration for analysis
#[derive(Debug, Clone)]
pub struct AnalysisConfig {
    pub numeric_policy: NumericPolicy,
    pub min_count: u32,
    pub pseudocount: u32,
    pub method: AnalysisMethod,
    pub phased: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AnalysisMethod {
    Single, // Single global dispersion parameter
    Linear, // Linear dispersion model: rho = expit(d1 + d2*((N-center)/scale))
}

/// Nuisance parameters fitted under the balanced beta-binomial null.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DispersionParameters {
    Single {
        rho: f64,
    },
    Linear {
        d1: f64,
        d2: f64,
        depth_center: f64,
        depth_scale: f64,
    },
}

impl DispersionParameters {
    fn validate_for(self, method: AnalysisMethod) -> Result<Self> {
        match (method, self) {
            (AnalysisMethod::Single, Self::Single { rho }) => {
                if !rho.is_finite() || !(0.0..=1.0).contains(&rho) {
                    anyhow::bail!("fixed scalar rho must be finite and in [0, 1]");
                }
            }
            (
                AnalysisMethod::Linear,
                Self::Linear {
                    d1,
                    d2,
                    depth_center,
                    depth_scale,
                },
            ) => {
                if !d1.is_finite() || !d2.is_finite() {
                    anyhow::bail!("fixed linear dispersion parameters must be finite");
                }
                if !depth_center.is_finite() {
                    anyhow::bail!("fixed linear depth center must be finite");
                }
                if !depth_scale.is_finite() || depth_scale <= 0.0 {
                    anyhow::bail!("fixed linear depth scale must be finite and positive");
                }
            }
            (AnalysisMethod::Single, Self::Linear { .. }) => {
                anyhow::bail!("method 'single' requires a fixed scalar rho");
            }
            (AnalysisMethod::Linear, Self::Single { .. }) => {
                anyhow::bail!(
                    "method 'linear' requires fixed linear_d1, linear_d2, \
                     linear_depth_center, and linear_depth_scale"
                );
            }
        }
        Ok(self)
    }

    #[inline]
    fn rho_at_depth(self, n: u32) -> f64 {
        match self {
            Self::Single { rho } => clamp_rho(rho),
            Self::Linear {
                d1,
                d2,
                depth_center,
                depth_scale,
            } => {
                let standardized_depth = (n as f64 - depth_center) / depth_scale;
                clamp_rho(expit(d1 + standardized_depth * d2))
            }
        }
    }

    pub fn rho(self) -> Option<f64> {
        match self {
            Self::Single { rho } => Some(rho),
            Self::Linear { .. } => None,
        }
    }

    pub fn linear_params(self) -> Option<(f64, f64)> {
        match self {
            Self::Single { .. } => None,
            Self::Linear { d1, d2, .. } => Some((d1, d2)),
        }
    }

    pub fn linear_depth_standardization(self) -> Option<(f64, f64)> {
        match self {
            Self::Single { .. } => None,
            Self::Linear {
                depth_center,
                depth_scale,
                ..
            } => Some((depth_center, depth_scale)),
        }
    }
}

/// Result of nuisance-only fitting on one independent table.
#[derive(Debug, Clone, Copy)]
pub struct DispersionFit {
    pub numeric_policy: NumericPolicy,
    pub parameters: DispersionParameters,
    pub n_observations: usize,
}

impl Default for AnalysisConfig {
    fn default() -> Self {
        Self {
            numeric_policy: NumericPolicy::Auto,
            min_count: 10,
            pseudocount: 1,
            method: AnalysisMethod::Single,
            phased: false,
        }
    }
}

// ============================================================================
// Rho Parameter Bounds (Issue #228)
// ============================================================================

/// Regularization for exact endpoints, where archived beta-binomial shapes
/// are undefined. Interior values retain the archived parameter unchanged.
const RHO_EPSILON: f64 = 1e-10;

/// Regularize exact endpoints without clipping valid interior dispersion.
///
/// The beta-binomial parameterization uses alpha = mu * (1-rho) / rho, which
/// causes division by zero when rho=0 and produces zero alpha/beta when rho=1.
///
/// # Note on Silent Clamping
///
/// This function does not log warnings when clamping occurs because it is called
/// in tight optimization loops where logging would impact performance. Extreme
/// rho values (at boundaries) may indicate data quality issues. The Python
/// implementation (`as_analysis.py`) supports optional warning via `warn=True`.
#[inline]
fn clamp_rho(rho: f64) -> f64 {
    if rho <= 0.0 {
        RHO_EPSILON
    } else if rho >= 1.0 {
        1.0 - RHO_EPSILON
    } else {
        // Subnormal positive rho can overflow the reciprocal used to form
        // the shape parameters. All such values have the same binomial limit.
        rho.max(f64::MIN_POSITIVE)
    }
}

/// Deduplicate variants to match Python's `df[keep_cols].drop_duplicates()`.
///
/// Python keeps columns: chrom, pos, ref_count, alt_count, N, region (+ GT if phased)
/// and removes exact duplicate rows. This ensures parity with Python's behavior.
fn deduplicate_variants(variants: Vec<VariantCounts>, phased: bool) -> Result<Vec<VariantCounts>> {
    let mut seen: HashSet<DedupeKey> = HashSet::new();
    let mut result = Vec::with_capacity(variants.len());

    for v in variants {
        let key = DedupeKey {
            chrom: v.chrom.clone(),
            pos: v.pos,
            ref_allele: v.ref_allele.clone(),
            alt_allele: v.alt_allele.clone(),
            region: v.region.clone(),
            ref_count: v.ref_count,
            alt_count: v.alt_count,
            n: checked_depth(&v)?,
            gt: if phased { v.gt } else { None },
        };
        if seen.insert(key) {
            result.push(v);
        }
    }
    Ok(result)
}

fn validate_phased_gt(variant: &VariantCounts) -> Result<()> {
    anyhow::ensure!(
        matches!(variant.gt, Some(0 | 1)),
        "Invalid GT {:?} at {}:{}. --phased requires 0|1 or 1|0 at every retained observation",
        variant.raw_gt,
        variant.chrom,
        variant.pos
    );
    Ok(())
}

/// Sigmoid function (inverse logit): expit(x) = 1 / (1 + e^-x)
///
/// Numerically stable implementation that avoids overflow for large |x|.
#[inline]
fn expit(x: f64) -> f64 {
    // Preserve SciPy's expression, including its rounding for negative inputs.
    // IEEE exp overflow gives infinity and the quotient remains the valid 0.
    1.0 / (1.0 + (-x).exp())
}

// ============================================================================
// Core Statistical Functions
// ============================================================================

/// Calculate beta-binomial log-likelihood (negative for optimization)
///
/// Python equivalent: `opt_prob()` in as_analysis.py
///
/// # Arguments
/// * `prob` - Probability parameter (0 to 1)
/// * `rho` - Dispersion parameter (0 to 1), will be clamped to safe range
/// * `k` - Reference allele count
/// * `n` - Total count
///
/// # Returns
/// Negative log-likelihood value (for minimization)
#[allow(dead_code)]
pub fn opt_prob(prob: f64, rho: f64, k: u32, n: u32) -> Result<f64> {
    opt_prob_with_policy(prob, rho, k, n, NumericPolicy::Wide, true)
}

fn opt_prob_with_policy(
    prob: f64,
    rho: f64,
    k: u32,
    n: u32,
    policy: NumericPolicy,
    scalar: bool,
) -> Result<f64> {
    // Clamp rho to prevent division by zero (Issue #228)
    let rho = clamp_rho(rho);

    // Convert to alpha/beta parameters for beta-binomial
    let alpha = prob * (1.0 - rho) / rho;
    let beta = (1.0 - prob) * (1.0 - rho) / rho;

    Ok(-policy.logpmf(k, n, alpha, beta, scalar)?)
}

/// Calculate beta-binomial log-likelihood for array of counts
///
/// Python equivalent: Used in `single_model()` for null/alt likelihood
fn betabinom_logpmf_sum_with_policy(
    ref_counts: &[u32],
    n_array: &[u32],
    alpha: f64,
    beta: f64,
    policy: NumericPolicy,
) -> Result<f64> {
    let values: Vec<_> = ref_counts
        .iter()
        .zip(n_array)
        .map(|(&k, &n)| policy.logpmf(k, n, alpha, beta, false))
        .collect::<Result<_>>()?;
    Ok(numpy_sum(&values))
}

// ============================================================================
// Optimization Functions
// ============================================================================

/// Null likelihood relative to the binomial at p = 1/2. Removing a constant
/// preserves the optimizer while avoiding system-dependent log-gamma terms.
/// For t = rho/(1-rho) the two rising factorials use 2t, the total uses t.
fn null_log_ratio(counts: &[u32], depths: &[u32], max_depth: usize, rho: f64) -> f64 {
    let t = rho / (1.0 - rho);
    let factors = |step: f64| {
        let mut prefix = Vec::with_capacity(max_depth + 1);
        let (mut sum, mut carry) = (0.0, 0.0);
        prefix.push(sum);
        for j in 0..max_depth {
            let y = libm::log1p(step * j as f64) - carry;
            let next = sum + y;
            carry = (next - sum) - y;
            sum = next;
            prefix.push(sum);
        }
        prefix
    };
    let allele = factors(2.0 * t);
    let total = factors(t);
    let terms: Vec<_> = counts
        .iter()
        .zip(depths)
        .map(|(&k, &n)| allele[k as usize] + allele[(n - k) as usize] - total[n as usize])
        .collect();
    numpy_sum(&terms)
}

/// Optimize dispersion parameter using Brent's method
///
/// Python equivalent: `minimize_scalar()` in scipy.optimize
fn optimize_dispersion(ref_counts: &[u32], n_array: &[u32], policy: NumericPolicy) -> Result<f64> {
    if matches!(policy, NumericPolicy::Centered) {
        let max_depth = n_array.iter().copied().max().unwrap_or_default() as usize;
        anyhow::ensure!(
            max_depth <= u16::MAX as usize,
            "centered diagnostic supports up to 65535 total votes after pseudocounts"
        );
        let objective = |rho| -null_log_ratio(ref_counts, n_array, max_depth, clamp_rho(rho));
        return scipy_bounded_minimize(objective, 0.0, 1.0, 1e-5, 500);
    }
    // Objective function: negative log-likelihood of null model (prob=0.5)
    let objective = |rho: f64| -> f64 {
        // Clamp rho to prevent division by zero (Issue #228)
        let rho = clamp_rho(rho);
        let alpha = 0.5 * (1.0 - rho) / rho;
        let beta = 0.5 * (1.0 - rho) / rho;

        match betabinom_logpmf_sum_with_policy(ref_counts, n_array, alpha, beta, policy) {
            Ok(ll) => -ll, // Return negative for minimization
            Err(_) => f64::INFINITY,
        }
    };

    // Match scipy.optimize.minimize_scalar(method="bounded") used by AHO.
    // In sparse donors the MLE can be far below 0.001, so imposing a floor
    // changes the null likelihood and every downstream p-value.
    scipy_bounded_minimize(objective, 0.0, 1.0, 1e-5, 500)
}

/// Fit the archived pseudocounted-depth predictor without converting its
/// coefficients. The reusable raw-depth origin is shifted by the pseudocount.
#[cfg(not(feature = "research-linear"))]
fn optimize_dispersion_linear(
    ref_counts: &[u32],
    n_array: &[u32],
    raw_depths: &[u32],
    policy: NumericPolicy,
) -> Result<(f64, f64, f64, f64)> {
    if ref_counts.len() != n_array.len() || ref_counts.len() != raw_depths.len() {
        anyhow::bail!("linear dispersion inputs have inconsistent lengths");
    }
    if raw_depths.is_empty() {
        anyhow::bail!("cannot fit linear dispersion without observations");
    }

    let objective = |params: [f64; 2]| -> f64 {
        let (d1, d2) = (params[0], params[1]);
        if !d1.is_finite() || !d2.is_finite() {
            return f64::INFINITY;
        }
        let mut values = Vec::with_capacity(ref_counts.len());

        for (&ref_count, &n) in ref_counts.iter().zip(n_array.iter()) {
            let predictor = d1 + f64::from(n) * d2;
            if predictor.is_nan() {
                return f64::INFINITY;
            }
            let rho = clamp_rho(expit(predictor.clamp(-10.0, 10.0)));
            let alpha = 0.5 * (1.0 - rho) / rho;

            // Beta-binomial log-pmf with α = β (null: p=0.5)
            if let Ok(log_pmf) = policy.logpmf(ref_count, n, alpha, alpha, false) {
                values.push(log_pmf);
            } else {
                return f64::INFINITY;
            }
        }

        -numpy_sum(&values)
    };

    // Match scipy.optimize.minimize(method="Nelder-Mead", x0=(0, 0)):
    // default simplex, xatol=fatol=1e-4, maxiter=maxfev=400 for two parameters.
    let (intercept, slope) = nelder_mead_2d(objective, [0.0, 0.0], 1e-4, 400)?;
    let offset = f64::from(n_array[0]) - f64::from(raw_depths[0]);
    if n_array
        .iter()
        .zip(raw_depths)
        .any(|(&n, &raw)| (f64::from(n) - f64::from(raw)) != offset)
    {
        anyhow::bail!("linear fit requires a consistent pseudocount offset");
    }
    // Nraw - (-offset) evaluates the original adjusted depth exactly. Avoid
    // mean/std coefficient conversion, whose roundtrip can change a tied basin.
    Ok((intercept, slope, -offset, 1.0))
}

/// Optimize probability parameter for alternative model
///
/// Python equivalent: `parse_opt()` calling `minimize_scalar(opt_prob, ...)`
fn optimize_prob(
    ref_counts: &[u32],
    n_array: &[u32],
    disp: f64,
    policy: NumericPolicy,
) -> Result<(f64, f64)> {
    // For single SNP, optimize directly
    if ref_counts.len() == 1 {
        let objective = |prob: f64| -> f64 {
            opt_prob_with_policy(prob, disp, ref_counts[0], n_array[0], policy, true)
                .unwrap_or(f64::INFINITY)
        };

        let mu = scipy_bounded_minimize(objective, 0.0, 1.0, 1e-5, 500)?;
        let k = ref_counts[0];
        let other = n_array[0] - k;
        // Concavity gives an upper bound on the improvement over 1/2.
        // Paired terms cancel in the derivative, leaving |k - other|
        // terms of magnitude at most 1/(1/2 + min(k,other)/concentration).
        let factor = disp / (1.0 - disp);
        let bound = (mu - 0.5).abs() * f64::from(k.abs_diff(other))
            / (0.5 + f64::from(k.min(other)) * factor);
        if bound < 1e-17 {
            return Ok((-objective(0.5), 0.5));
        }
        // A tiny gain between two log masses can lose its sign when the
        // masses are evaluated separately. Pair common factors in the
        // likelihood ratio and cap direct summation work at large depths.
        if bound < 1e-8 && n_array[0] <= 1_000_000 {
            let (small, large) = (k.min(other), k.max(other));
            let d = if k >= other { mu - 0.5 } else { 0.5 - mu };
            let shift = |i: u32| d / (0.5 + f64::from(i) * factor);
            let paired = (0..small).map(|i| (-shift(i).powi(2)).ln_1p()).sum::<f64>();
            let extra = (small..large).map(|i| shift(i).ln_1p()).sum::<f64>();
            let gain = paired + extra;
            return if gain > 0.0 {
                Ok((-objective(0.5) + gain, mu))
            } else {
                Ok((-objective(0.5), 0.5))
            };
        }
        let alt_ll = -objective(mu);
        return Ok((alt_ll, mu));
    }

    // For multiple SNPs, sum log-likelihoods
    let objective = |prob: f64| -> f64 {
        let mut sum = 0.0;
        for (k, n) in ref_counts.iter().zip(n_array.iter()) {
            match opt_prob_with_policy(prob, disp, *k, *n, policy, false) {
                Ok(nll) => sum += nll,
                Err(_) => return f64::INFINITY,
            }
        }
        sum
    };

    let mu = scipy_bounded_minimize(objective, 0.0, 1.0, 1e-5, 500)?;
    let alt_ll = -objective(mu);
    Ok((alt_ll, mu))
}

/// Optimize probability for phased data using known genotype phase.
///
/// Python equivalent: `parse_opt()` phased branch calling
/// `minimize_scalar(opt_phased_new, ...)` in as_analysis.py (L213-256, L118-140).
///
/// The phase array is first normalized so the first SNP is the reference
/// (`if gt[0] > 0 { gt = 1 - gt }`), matching Python's
/// `if gt_array[0] > 0: gt_array = 1 - gt_array`. The objective then sums
/// `opt_prob(|prob - gt_i|, disp, ref_i, n_i)` across the region and is
/// minimized over `prob` in (0, 1).
///
/// # Arguments
/// * `ref_counts` - Reference allele counts for the region
/// * `n_array` - Total counts for the region
/// * `gt_array` - Genotype phase per variant (0 or 1)
/// * `disp` - Per-SNP dispersion (rho) slice, aligned 1:1 with ref/n/gt. A
///   length-1 slice broadcasts to all SNPs (matches the single/per-region scalar
///   path); a multi-element slice supplies a distinct rho per SNP (linear model's
///   per-row rho, mirroring Python's per-row `df["disp"]`).
///
/// # Returns
/// Tuple of (alt_ll, mu) - alternative-model log-likelihood and imbalance proportion
fn optimize_prob_phased(
    ref_counts: &[u32],
    n_array: &[u32],
    gt_array: &[u8],
    disp: &[f64],
    policy: NumericPolicy,
) -> Result<(f64, f64)> {
    // Normalize phase so the first SNP is with respect to ref (matches Python).
    let flip = gt_array.first().is_some_and(|&g| g > 0);
    let gt_norm: Vec<u8> = gt_array
        .iter()
        .map(|&g| if flip { 1 - g } else { g })
        .collect();

    // objective(prob) = Σ opt_prob(|prob - gt_i|, rho_i, ref_i, n_i)
    // rho_i is the per-SNP dispersion (disp[i]) when a per-row slice is supplied,
    // or disp[0] broadcast across all SNPs for the scalar/single case.
    let objective = |prob: f64| -> f64 {
        let mut sum = 0.0;
        for (i, ((&k, &n), &g)) in ref_counts
            .iter()
            .zip(n_array.iter())
            .zip(gt_norm.iter())
            .enumerate()
        {
            let rho = if disp.len() > 1 { disp[i] } else { disp[0] };
            let phased_prob = (prob - g as f64).abs();
            match opt_prob_with_policy(phased_prob, rho, k, n, policy, false) {
                Ok(nll) => sum += nll,
                Err(_) => return f64::INFINITY,
            }
        }
        sum
    };

    let mu = scipy_bounded_minimize(objective, 0.0, 1.0, 1e-5, 500)?;
    let alt_ll = -objective(mu);
    Ok((alt_ll, mu))
}

/// Optimize probability for unphased data using dynamic programming.
///
/// Python equivalent: `opt_unphased_dp()` in as_analysis.py
///
/// Preserve archived Python: anchor the first SNP to its reference allele,
/// then marginalize both orientations for each subsequent SNP.
///
/// # Arguments
/// * `prob` - Probability parameter (0 to 1)
/// * `disp` - Dispersion parameter(s). If slice length > 1, first element is for
///   first position and remaining elements are for subsequent positions.
/// * `first_ref` - Reference count for first position
/// * `first_n` - Total count for first position
/// * `phase_ref` - Reference counts for subsequent positions
/// * `phase_n` - Total counts for subsequent positions
///
/// # Returns
/// Negative log-likelihood value (for minimization)
#[allow(dead_code)]
pub fn optimize_prob_unphased_dp(
    prob: f64,
    disp: &[f64],
    first_ref: u32,
    first_n: u32,
    phase_ref: &[u32],
    phase_n: &[u32],
) -> Result<f64> {
    optimize_prob_unphased_dp_with_policy(
        prob,
        disp,
        first_ref,
        first_n,
        phase_ref,
        phase_n,
        NumericPolicy::Wide,
    )
}

fn optimize_prob_unphased_dp_with_policy(
    prob: f64,
    disp: &[f64],
    first_ref: u32,
    first_n: u32,
    phase_ref: &[u32],
    phase_n: &[u32],
    policy: NumericPolicy,
) -> Result<f64> {
    if disp.is_empty() {
        anyhow::bail!("at least one dispersion value is required");
    }

    // Split per-variant dispersion for first vs subsequent positions (linear model)
    let (first_disp, phase_disp): (f64, &[f64]) = if disp.len() > 1 {
        (disp[0], &disp[1..])
    } else {
        // Scalar dispersion: use same value for all positions
        (disp[0], disp)
    };

    // Average orientations only after the first SNP, as in archived Python.
    // For each SNP:
    //   log(0.5 * p1 + 0.5 * p2) = ln(0.5) + logaddexp(ln(p1), ln(p2))
    let orientation_log_likelihood = |ref_count: u32, n: u32, rho: f64| -> Result<(f64, f64)> {
        let rho = clamp_rho(rho);
        let alpha1 = prob * (1.0 - rho) / rho;
        let beta1 = (1.0 - prob) * (1.0 - rho) / rho;
        let lp1 = policy.logpmf(ref_count, n, alpha1, beta1, false)?;
        // Python calls opt_prob(1-prob), recomputing both shape parameters.
        // Swapping alpha/beta avoids a subtraction and changes last-bit rounding.
        let opposite_prob = 1.0 - prob;
        let alpha2 = opposite_prob * (1.0 - rho) / rho;
        let beta2 = (1.0 - opposite_prob) * (1.0 - rho) / rho;
        let lp2 = policy.logpmf(ref_count, n, alpha2, beta2, false)?;
        Ok((lp1, lp2))
    };

    let first_nll = opt_prob_with_policy(prob, first_disp, first_ref, first_n, policy, true)?;
    let mut log_likelihood = -first_nll;
    let mut previous_probability = 1.0;
    let mut product_is_normal = true;

    for (i, (&ref_count, &n)) in phase_ref.iter().zip(phase_n.iter()).enumerate() {
        let rho = if phase_disp.len() > 1 {
            phase_disp[i.min(phase_disp.len() - 1)]
        } else {
            phase_disp[0]
        };
        let (lp1, lp2) = orientation_log_likelihood(ref_count, n, rho)?;
        log_likelihood += (0.5_f64).ln() + logaddexp(lp1, lp2);
        if product_is_normal {
            // Preserve the archived sequential probability recurrence when safe.
            let phase1 = previous_probability * lp1.exp();
            let phase2 = previous_probability * lp2.exp();
            previous_probability = 0.5 * phase1 + 0.5 * phase2;
            product_is_normal = previous_probability.is_normal();
        }
    }

    if product_is_normal {
        return Ok(first_nll - previous_probability.ln());
    }
    // Preserve stable inference when the archive's product loses range.
    if !log_likelihood.is_finite() {
        return Ok(f64::INFINITY);
    }
    Ok(-log_likelihood)
}

/// Numerically stable two-argument log-sum-exp: ln(exp(a) + exp(b)).
///
/// Follows NumPy's `np.logaddexp` arithmetic with log1p of the smaller
/// exponential, avoiding overflow and retaining small contributions.
#[inline]
fn logaddexp(a: f64, b: f64) -> f64 {
    // NumPy uses log1p for the smaller exponential; log(1 + exp(...))
    // rounds differently and can alter a symmetric optimizer's branch.
    if a == b {
        a + std::f64::consts::LN_2
    } else if a > b {
        a + (b - a).exp().ln_1p()
    } else {
        b + (a - b).exp().ln_1p()
    }
}

/// Bounded Brent minimizer matching SciPy's default scalar-bounded routine.
fn scipy_bounded_minimize<F>(f: F, x1: f64, x2: f64, xatol: f64, maxfun: usize) -> Result<f64>
where
    F: Fn(f64) -> f64,
{
    scipy_bounded_minimize_traced(f, x1, x2, xatol, maxfun, |_, _, _, _, _| {})
}

/// Diagnostic hook records candidate, objective, updated interval and acceptance.
/// The regular wrapper supplies an empty hook; no production output is changed.
fn scipy_bounded_minimize_traced<F, T>(
    f: F,
    x1: f64,
    x2: f64,
    xatol: f64,
    maxfun: usize,
    mut trace: T,
) -> Result<f64>
where
    F: Fn(f64) -> f64,
    T: FnMut(f64, f64, f64, f64, bool),
{
    if !x1.is_finite() || !x2.is_finite() || x1 > x2 {
        anyhow::bail!("invalid bounded optimization interval");
    }
    let sqrt_eps = (2.2e-16_f64).sqrt();
    let golden_mean = 0.5 * (3.0 - 5.0_f64.sqrt());
    let (mut a, mut b) = (x1, x2);
    let mut fulc = a + golden_mean * (b - a);
    let (mut nfc, mut xf) = (fulc, fulc);
    let (mut rat, mut e) = (0.0_f64, 0.0_f64);
    let mut fx = f(xf);
    let (mut ffulc, mut fnfc) = (fx, fx);
    trace(xf, fx, a, b, true);
    let mut fu = f64::INFINITY;
    let mut calls = 1_usize;
    let mut xm = 0.5 * (a + b);
    let mut tol1 = sqrt_eps * xf.abs() + xatol / 3.0;
    let mut tol2 = 2.0 * tol1;

    while (xf - xm).abs() > tol2 - 0.5 * (b - a) {
        let mut golden = true;
        if e.abs() > tol1 {
            let r = (xf - nfc) * (fx - ffulc);
            let q0 = (xf - fulc) * (fx - fnfc);
            let mut p = (xf - fulc) * q0 - (xf - nfc) * r;
            let mut q = 2.0 * (q0 - r);
            if q > 0.0 {
                p = -p;
            }
            q = q.abs();
            let previous_e = e;
            e = rat;
            if p.abs() < (0.5 * q * previous_e).abs() && p > q * (a - xf) && p < q * (b - xf) {
                rat = p / q;
                let candidate = xf + rat;
                if candidate - a < tol2 || b - candidate < tol2 {
                    rat = tol1 * if xm - xf >= 0.0 { 1.0 } else { -1.0 };
                }
                golden = false;
            }
        }
        if golden {
            e = if xf >= xm { a - xf } else { b - xf };
            rat = golden_mean * e;
        }

        let direction = if rat >= 0.0 { 1.0 } else { -1.0 };
        let x = xf + direction * rat.abs().max(tol1);
        fu = f(x);
        calls += 1;
        let accepted = fu <= fx;
        if accepted {
            if x >= xf {
                a = xf;
            } else {
                b = xf;
            }
            fulc = nfc;
            ffulc = fnfc;
            nfc = xf;
            fnfc = fx;
            xf = x;
            fx = fu;
        } else {
            if x < xf {
                a = x;
            } else {
                b = x;
            }
            if fu <= fnfc || nfc == xf {
                fulc = nfc;
                ffulc = fnfc;
                nfc = x;
                fnfc = fu;
            } else if fu <= ffulc || fulc == xf || fulc == nfc {
                fulc = x;
                ffulc = fu;
            }
        }

        trace(x, fu, a, b, accepted);
        xm = 0.5 * (a + b);
        tol1 = sqrt_eps * xf.abs() + xatol / 3.0;
        tol2 = 2.0 * tol1;
        if calls >= maxfun {
            anyhow::bail!("bounded scalar optimization exceeded {maxfun} evaluations");
        }
    }
    if !xf.is_finite() || !fx.is_finite() || fu.is_nan() {
        anyhow::bail!("bounded scalar optimization produced a non-finite result");
    }
    Ok(xf)
}

/// Nelder-Mead simplex optimization for 2D functions
///
/// Used for fitting linear dispersion parameters (d1, d2).
/// Equivalent to scipy's minimize(..., method="Nelder-Mead")
fn nelder_mead_2d<F>(f: F, x0: [f64; 2], tol: f64, max_iter: usize) -> Result<(f64, f64)>
where
    F: Fn([f64; 2]) -> f64,
{
    let step = |x: f64| if x == 0.0 { 0.00025 } else { 1.05 * x };
    let mut simplex = [
        (x0, f(x0)),
        ([step(x0[0]), x0[1]], f([step(x0[0]), x0[1]])),
        ([x0[0], step(x0[1])], f([x0[0], step(x0[1])])),
    ];
    let mut evaluations = 3;
    let mut evaluate = |point| {
        if evaluations >= max_iter {
            None
        } else {
            evaluations += 1;
            Some(f(point))
        }
    };
    'iterations: for _ in 1..max_iter {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
        let (best, best_value) = simplex[0];
        let (second, second_value) = simplex[1];
        let (worst, worst_value) = simplex[2];
        let coordinate_spread = simplex[1..]
            .iter()
            .flat_map(|(x, _)| [(x[0] - best[0]).abs(), (x[1] - best[1]).abs()])
            .fold(0.0, f64::max);
        let objective_spread = simplex[1..]
            .iter()
            .map(|(_, value)| (value - best_value).abs())
            .fold(0.0, f64::max);
        if coordinate_spread <= tol && objective_spread <= tol {
            break;
        }
        let center = [0.5 * (best[0] + second[0]), 0.5 * (best[1] + second[1])];
        let reflected = [2.0 * center[0] - worst[0], 2.0 * center[1] - worst[1]];
        let Some(reflected_value) = evaluate(reflected) else {
            break;
        };
        if reflected_value < best_value {
            let expanded = [
                3.0 * center[0] - 2.0 * worst[0],
                3.0 * center[1] - 2.0 * worst[1],
            ];
            let Some(expanded_value) = evaluate(expanded) else {
                break;
            };
            simplex[2] = if expanded_value < reflected_value {
                (expanded, expanded_value)
            } else {
                (reflected, reflected_value)
            };
        } else if reflected_value < second_value {
            simplex[2] = (reflected, reflected_value);
        } else {
            let outside = reflected_value < worst_value;
            let contracted = if outside {
                [
                    1.5 * center[0] - 0.5 * worst[0],
                    1.5 * center[1] - 0.5 * worst[1],
                ]
            } else {
                [
                    0.5 * center[0] + 0.5 * worst[0],
                    0.5 * center[1] + 0.5 * worst[1],
                ]
            };
            let Some(contracted_value) = evaluate(contracted) else {
                break;
            };
            let accept = if outside {
                contracted_value <= reflected_value
            } else {
                contracted_value < worst_value
            };
            if accept {
                simplex[2] = (contracted, contracted_value);
            } else {
                for point in simplex.iter_mut().skip(1) {
                    point.0 = [
                        best[0] + 0.5 * (point.0[0] - best[0]),
                        best[1] + 0.5 * (point.0[1] - best[1]),
                    ];
                    let Some(value) = evaluate(point.0) else {
                        break 'iterations;
                    };
                    point.1 = value;
                }
            }
        }
    }
    simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
    if !simplex[0].1.is_finite() {
        anyhow::bail!("linear dispersion optimization produced no finite objective");
    }
    Ok((simplex[0].0[0], simplex[0].0[1]))
}

// ============================================================================
// FDR Correction
// ============================================================================

/// Benjamini-Hochberg FDR correction
///
/// Python equivalent: `false_discovery_control(pvals, method="bh")`
pub fn fdr_correction(pvals: &[f64]) -> Vec<f64> {
    let n = pvals.len();
    if n == 0 {
        return vec![];
    }

    // Create indexed p-values for sorting
    let mut indexed_pvals: Vec<(usize, f64)> = pvals.iter().copied().enumerate().collect();

    // Sort by p-value (ascending, NaN-safe total ordering)
    indexed_pvals.sort_by(|a, b| a.1.total_cmp(&b.1));

    // Calculate BH-adjusted p-values
    let mut adjusted = vec![0.0; n];
    let mut prev_adj = 1.0;

    for (rank, (idx, pval)) in indexed_pvals.iter().enumerate().rev() {
        let adj_pval = (pval * n as f64 / (rank + 1) as f64).min(prev_adj).min(1.0);
        adjusted[*idx] = adj_pval;
        prev_adj = adj_pval;
    }

    adjusted
}

// ============================================================================
// Main Analysis Functions
// ============================================================================

/// Single dispersion model analysis
///
/// Python equivalent: `single_model()` in as_analysis.py
#[allow(dead_code)]
fn single_model_with_dispersion(
    variants: Vec<VariantCounts>,
    phased: bool,
) -> Result<(Vec<ImbalanceResult>, f64)> {
    if variants.is_empty() {
        return Ok((vec![], f64::NAN));
    }

    eprintln!("Optimizing dispersion parameter...");
    let parameters =
        fit_dispersion_parameters(&variants, AnalysisMethod::Single, 0, NumericPolicy::Wide)?;
    let DispersionParameters::Single { rho: disp } = parameters else {
        unreachable!("single fit returned linear parameters")
    };
    eprintln!("  Dispersion: {disp:.6}");
    let results =
        test_fixed_dispersion(variants, phased, parameters, false, 0, NumericPolicy::Wide)?;
    Ok((results, disp))
}

#[allow(dead_code)]
pub fn single_model(variants: Vec<VariantCounts>, phased: bool) -> Result<Vec<ImbalanceResult>> {
    Ok(single_model_with_dispersion(variants, phased)?.0)
}

/// Linear dispersion model analysis
///
/// Python equivalent: `linear_model()` in as_analysis.py
/// Fits the archived pseudocounted-depth predictor and returns equivalent
/// standardized raw-depth parameters for reuse.
#[allow(dead_code)]
pub fn linear_model_with_dispersion(
    variants: Vec<VariantCounts>,
    phased: bool,
) -> Result<(Vec<ImbalanceResult>, f64, f64)> {
    if variants.is_empty() {
        return Ok((vec![], f64::NAN, f64::NAN));
    }

    eprintln!("Optimizing linear dispersion parameters...");
    let parameters =
        fit_dispersion_parameters(&variants, AnalysisMethod::Linear, 0, NumericPolicy::Wide)?;
    let DispersionParameters::Linear { d1, d2, .. } = parameters else {
        unreachable!("linear fit returned scalar parameters")
    };
    eprintln!("  d1 = {d1:.6}, d2 = {d2:.6}");
    let results =
        test_fixed_dispersion(variants, phased, parameters, false, 0, NumericPolicy::Wide)?;
    Ok((results, d1, d2))
}

#[allow(dead_code)]
pub fn linear_model(variants: Vec<VariantCounts>, phased: bool) -> Result<Vec<ImbalanceResult>> {
    Ok(linear_model_with_dispersion(variants, phased)?.0)
}

fn fit_dispersion_parameters(
    variants: &[VariantCounts],
    method: AnalysisMethod,
    pseudocount: u32,
    policy: NumericPolicy,
) -> Result<DispersionParameters> {
    if variants.is_empty() {
        anyhow::bail!("cannot fit dispersion without observations");
    }

    let ref_counts: Vec<u32> = variants.iter().map(|variant| variant.ref_count).collect();
    let n_array: Vec<u32> = variants.iter().map(checked_depth).collect::<Result<_>>()?;
    match method {
        AnalysisMethod::Single => Ok(DispersionParameters::Single {
            rho: optimize_dispersion(&ref_counts, &n_array, policy)?,
        }),
        AnalysisMethod::Linear => {
            let raw_depths: Vec<u32> = variants
                .iter()
                .map(|variant| raw_depth(variant, pseudocount))
                .collect::<Result<_>>()?;
            let (d1, d2, depth_center, depth_scale) =
                optimize_dispersion_linear(&ref_counts, &n_array, &raw_depths, policy)?;
            Ok(DispersionParameters::Linear {
                d1,
                d2,
                depth_center,
                depth_scale,
            })
        }
    }
}

fn checked_depth(variant: &VariantCounts) -> Result<u32> {
    variant
        .ref_count
        .checked_add(variant.alt_count)
        .with_context(|| {
            format!(
                "read depth exceeds UInt32 at {}:{} (region {})",
                variant.chrom, variant.pos, variant.region
            )
        })
}

fn checked_region_sum(mut values: impl Iterator<Item = u32>, region: &str) -> Result<u32> {
    values.try_fold(0_u32, |total, count| {
        total
            .checked_add(count)
            .with_context(|| format!("aggregated read counts exceed UInt32 for region {region}"))
    })
}

fn raw_depth(variant: &VariantCounts, pseudocount: u32) -> Result<u32> {
    let raw_ref = variant.ref_count.checked_sub(pseudocount).ok_or_else(|| {
        anyhow::anyhow!("reference count is smaller than the configured pseudocount")
    })?;
    let raw_alt = variant.alt_count.checked_sub(pseudocount).ok_or_else(|| {
        anyhow::anyhow!("alternate count is smaller than the configured pseudocount")
    })?;
    raw_ref
        .checked_add(raw_alt)
        .ok_or_else(|| anyhow::anyhow!("raw read depth exceeds the supported range"))
}

/// Centered log likelihood for integer beta-binomial observations.
/// Pair shared rising factors around mu = 1/2 before taking logarithms.
/// The ratio cancels both the binomial coefficient and shape-sum factors.
#[derive(Clone, Copy)]
struct Contrast {
    paired: u32,
    larger: u32,
    orientation: f64,
    step: f64,
}

impl Contrast {
    fn gain(&self, d: f64) -> f64 {
        let mut gain = 0.;
        for j in 0..self.paired {
            let x = d / (0.5 + f64::from(j) * self.step);
            gain += (-x * x).ln_1p();
        }
        for j in self.paired..self.larger {
            gain += (self.orientation * d / (0.5 + f64::from(j) * self.step)).ln_1p();
        }
        gain
    }

    fn score(&self, d: f64) -> (f64, f64) {
        let (mut s, mut info) = (0., 0.);
        for j in 0..self.paired {
            let h = 0.5 + f64::from(j) * self.step;
            let z = (h - d) * (h + d);
            s -= 2. * d / z;
            info += 2. * (h * h + d * d) / (z * z);
        }
        for j in self.paired..self.larger {
            let h = 0.5 + f64::from(j) * self.step;
            let x = 1. / (h + self.orientation * d);
            s += self.orientation * x;
            info += x * x;
        }
        (s, info)
    }
}

fn centered_fit(
    counts: &[u32],
    depths: &[u32],
    rho: &[f64],
    phase: Option<&[u8]>,
) -> Result<(f64, f64)> {
    anyhow::ensure!(
        depths.iter().map(|&x| u64::from(x)).sum::<u64>() <= 65535,
        "centered diagnostic supports up to 65535 total votes after pseudocounts"
    );
    let mut rows = Vec::with_capacity(counts.len());
    for (i, &k) in counts.iter().enumerate() {
        let a = depths[i] - k;
        anyhow::ensure!(
            a > 0 && k > 0,
            "centered diagnostic requires both counts positive after pseudocounts"
        );
        let flip = phase.is_some_and(|g| g[i] != g[0]);
        let r = clamp_rho(rho[i]);
        rows.push(Contrast {
            paired: k.min(a),
            larger: k.max(a),
            orientation: if (k >= a) ^ flip { 1. } else { -1. },
            step: r / (1. - r),
        });
    }
    let (gain, d) = if phase.is_some() || rows.len() == 1 {
        // Strictly concave with positive counts. Safeguard the Newton step.
        let (mut low, mut high, mut d) = (-0.5, 0.5, 0.);
        for _ in 0..64 {
            let mut s = 0.;
            let mut info = 0.;
            for row in &rows {
                let (score, curv) = row.score(d);
                s += score;
                info += curv;
            }
            let trial = d + s / info;
            if (trial - d).abs() <= 2. * f64::EPSILON {
                break;
            }
            if s > 0. {
                low = d;
            } else {
                high = d;
            }
            d = if low < trial && trial < high {
                trial
            } else {
                0.5 * (low + high)
            };
        }
        (rows.iter().map(|r| r.gain(d)).sum::<f64>(), d)
    } else {
        // The first marker sets the reference orientation. Other markers
        // keep the two orientations with equal prior mass.
        let gain = |radius: f64| {
            let d = radius * rows[0].orientation;
            let mut sum = rows[0].gain(d);
            for row in &rows[1..] {
                let a = row.gain(d);
                let b = row.gain(-d);
                let z = 0.5 * (a - b).abs();
                let log_cosh = if z < 20. {
                    (2. * (0.5 * z).sinh().powi(2)).ln_1p()
                } else {
                    z + (-2. * z).exp().ln_1p() - std::f64::consts::LN_2
                };
                sum += 0.5 * (a + b) + log_cosh;
            }
            sum
        };
        // Refine candidate maxima separately. Mixture objectives can have
        // several stationary points. Always include the balanced null.
        let mut best = (0., 0.);
        let step = 0.5 / 64.;
        let mut before = f64::NEG_INFINITY;
        let mut here = gain(0.);
        for i in 0..=64 {
            let x = f64::from(i) * step;
            let next = if i >= 63 {
                f64::NEG_INFINITY
            } else {
                gain(x + step)
            };
            if i == 64 || (before <= here && here >= next) {
                let radius = scipy_bounded_minimize(
                    |z| -gain(z),
                    (x - step).max(0.),
                    (x + step).min(0.5),
                    1e-13,
                    500,
                )?;
                let v = gain(radius);
                if v > best.0 {
                    best = (v, radius * rows[0].orientation);
                }
            }
            before = here;
            here = next;
        }
        best
    };
    anyhow::ensure!(
        gain.is_finite() && gain >= -1e-10,
        "invalid centered likelihood gain"
    );
    Ok((gain.max(0.), 0.5 + d))
}

fn test_fixed_dispersion(
    variants: Vec<VariantCounts>,
    phased: bool,
    parameters: DispersionParameters,
    exact_snv_pvalues: bool,
    pseudocount: u32,
    policy: NumericPolicy,
) -> Result<Vec<ImbalanceResult>> {
    if exact_snv_pvalues {
        anyhow::bail!("Exact SNV p-values are not supported; use the archived chi-square LRT");
    }
    if variants.is_empty() {
        return Ok(vec![]);
    }

    let ref_counts: Vec<u32> = variants.iter().map(|variant| variant.ref_count).collect();
    let n_array: Vec<u32> = variants.iter().map(checked_depth).collect::<Result<_>>()?;
    let raw_depths: Vec<u32> = variants
        .iter()
        .map(|variant| raw_depth(variant, pseudocount))
        .collect::<Result<_>>()?;
    let rho_array: Vec<f64> = raw_depths
        .iter()
        .map(|&depth| parameters.rho_at_depth(depth))
        .collect();

    let mut region_map: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, variant) in variants.iter().enumerate() {
        region_map
            .entry(variant.region.clone())
            .or_default()
            .push(i);
    }

    for (region, indices) in &region_map {
        checked_region_sum(indices.iter().map(|&i| n_array[i]), region)?;
    }

    eprintln!(
        "Optimizing imbalance likelihood for {} regions...",
        region_map.len()
    );

    let results: Result<Vec<_>> = region_map
        .par_iter()
        .map(|(region, indices)| -> Result<ImbalanceResult> {
            let region_ref: Vec<u32> = indices.iter().map(|&i| ref_counts[i]).collect();
            let region_n: Vec<u32> = indices.iter().map(|&i| n_array[i]).collect();
            let region_rho: Vec<f64> = indices.iter().map(|&i| rho_array[i]).collect();

            let mut null_ll = 0.0;
            for ((&ref_count, &n), &rho) in region_ref
                .iter()
                .zip(region_n.iter())
                .zip(region_rho.iter())
            {
                let alpha = 0.5 * (1.0 - rho) / rho;
                null_ll += policy.logpmf(ref_count, n, alpha, alpha, false)?;
            }

            let all_gt = indices.iter().all(|&i| variants[i].gt.is_some());
            let (alt_ll, mu, lrt) = if policy == NumericPolicy::Centered {
                let phase = if phased && all_gt {
                    Some(
                        indices
                            .iter()
                            .map(|&i| variants[i].gt.unwrap())
                            .collect::<Vec<_>>(),
                    )
                } else {
                    None
                };
                let (gain, mu) =
                    centered_fit(&region_ref, &region_n, &region_rho, phase.as_deref())?;
                (null_ll + gain, mu, 2. * gain)
            } else {
                let (alt_ll, mu) = if phased && indices.len() > 1 && all_gt {
                    let region_gt: Vec<u8> = indices
                        .iter()
                        .map(|&i| variants[i].gt.expect("gt present (checked by all_gt)"))
                        .collect();
                    optimize_prob_phased(&region_ref, &region_n, &region_gt, &region_rho, policy)?
                } else if indices.len() > 1 {
                    let first_ref = region_ref[0];
                    let first_n = region_n[0];
                    let phase_ref = &region_ref[1..];
                    let phase_n = &region_n[1..];
                    let objective = |prob: f64| -> f64 {
                        optimize_prob_unphased_dp_with_policy(
                            prob,
                            &region_rho,
                            first_ref,
                            first_n,
                            phase_ref,
                            phase_n,
                            policy,
                        )
                        .unwrap_or(f64::INFINITY)
                    };
                    // Preserve the archived first-SNP reference orientation and domain.
                    let mu = scipy_bounded_minimize(objective, 0.0, 1.0, 1e-5, 500)?;
                    let alt_ll = -objective(mu);
                    (alt_ll, mu)
                } else {
                    optimize_prob(&region_ref, &region_n, region_rho[0], policy)?
                };

                (alt_ll, mu, (-2.0 * (null_ll - alt_ll)).max(0.0))
            };
            let chi2 = ChiSquared::new(1.0).context("Failed to create chi-squared distribution")?;
            let pval = chi2.sf(lrt);

            let total_ref = checked_region_sum(region_ref.iter().copied(), region)?;
            let total_alt =
                checked_region_sum(indices.iter().map(|&i| variants[i].alt_count), region)?;
            let total_n = checked_region_sum([total_ref, total_alt].into_iter(), region)?;

            Ok(ImbalanceResult {
                region: region.clone(),
                ref_count: total_ref,
                alt_count: total_alt,
                n: total_n,
                snp_count: indices.len(),
                null_ll,
                alt_ll,
                mu,
                lrt,
                pval,
                fdr_pval: 0.0,
            })
        })
        .collect();

    let mut results = results?;
    results.sort_by(|left, right| left.region.cmp(&right.region));
    let pvals: Vec<f64> = results.iter().map(|r| r.pval).collect();
    let fdr_pvals = fdr_correction(&pvals);
    for (result, fdr_pval) in results.iter_mut().zip(fdr_pvals.iter()) {
        result.fdr_pval = *fdr_pval;
    }
    Ok(results)
}

/// Main entry point for allelic imbalance analysis
///
/// Python equivalent: `get_imbalance()` in as_analysis.py
struct PreparedAnalysis {
    numeric_policy: NumericPolicy,
    variants: Vec<VariantCounts>,
    effective_phased: bool,
}

fn centered_applicable(method: AnalysisMethod, variants: &[VariantCounts]) -> bool {
    if method != AnalysisMethod::Single {
        return false;
    }
    let mut region_depths: HashMap<&str, u64> = HashMap::new();
    for v in variants {
        if v.ref_count == 0 || v.alt_count == 0 {
            return false;
        }
        let depth = u64::from(v.ref_count) + u64::from(v.alt_count);
        if depth > u64::from(u16::MAX) {
            return false;
        }
        let entry = region_depths.entry(v.region.as_str()).or_insert(0);
        *entry = entry.saturating_add(depth);
        if *entry > u64::from(u16::MAX) {
            return false;
        }
    }
    true
}

fn prepare_analysis(
    variants: Vec<VariantCounts>,
    config: &AnalysisConfig,
) -> Result<PreparedAnalysis> {
    anyhow::ensure!(
        !(config.numeric_policy == NumericPolicy::Centered
            && config.method == AnalysisMethod::Linear),
        "Centered arithmetic requires single dispersion"
    );
    let original_csv_safe = config.numeric_policy == NumericPolicy::OriginalCsv
        && variants.iter().all(|v| {
            v.ref_count
                .checked_add(config.pseudocount)
                .zip(v.alt_count.checked_add(config.pseudocount))
                .and_then(|(r, a)| r.checked_add(a))
                .is_some_and(|n| n < u32::from(u16::MAX))
        });
    let threshold = config
        .pseudocount
        .checked_mul(2)
        .and_then(|offset| config.min_count.checked_add(offset))
        .context("minimum count plus pseudocounts exceeds UInt32")?;
    let mut filtered = Vec::with_capacity(variants.len());
    for mut variant in variants {
        let context = || {
            format!(
                "pseudocounted allele count exceeds UInt32 at {}:{} (region {})",
                variant.chrom, variant.pos, variant.region
            )
        };
        variant.ref_count = variant
            .ref_count
            .checked_add(config.pseudocount)
            .with_context(context)?;
        variant.alt_count = variant
            .alt_count
            .checked_add(config.pseudocount)
            .with_context(context)?;
        if checked_depth(&variant)? >= threshold {
            filtered.push(variant);
        }
    }

    eprintln!("Processing {} variants after filtering", filtered.len());

    let phased = config.phased;
    if phased {
        filtered.iter().try_for_each(validate_phased_gt)?;
    }

    // Deduplicate variants for Python parity.
    // Python's get_imbalance() does: df[keep_cols].drop_duplicates()
    let before = filtered.len();
    let deduped = deduplicate_variants(filtered, phased)?;
    if deduped.len() < before {
        eprintln!(
            "Deduplicated {} → {} variants ({} duplicates removed)",
            before,
            deduped.len(),
            before - deduped.len()
        );
    }
    let numeric_policy = match config.numeric_policy {
        NumericPolicy::Centered => NumericPolicy::Centered,
        NumericPolicy::OriginalCsv => {
            if original_csv_safe {
                NumericPolicy::OriginalCsv
            } else {
                NumericPolicy::Wide
            }
        }
        NumericPolicy::Wide => NumericPolicy::Wide,
        NumericPolicy::Auto => {
            if centered_applicable(config.method, &deduped) {
                NumericPolicy::Centered
            } else {
                NumericPolicy::Wide
            }
        }
    };
    Ok(PreparedAnalysis {
        numeric_policy,
        variants: deduped,
        effective_phased: phased,
    })
}

fn remove_result_pseudocounts(results: &mut [ImbalanceResult], pseudocount: u32) -> Result<()> {
    for result in results {
        let region_pseudocount = u32::try_from(result.snp_count)
            .ok()
            .and_then(|count| pseudocount.checked_mul(count))
            .with_context(|| {
                format!(
                    "regional pseudocount exceeds UInt32 for region {}",
                    result.region
                )
            })?;
        let total_pseudocount = region_pseudocount
            .checked_mul(2)
            .context("regional depth pseudocount exceeds UInt32")?;
        result.ref_count = result
            .ref_count
            .checked_sub(region_pseudocount)
            .context("regional reference count is smaller than its pseudocount")?;
        result.alt_count = result
            .alt_count
            .checked_sub(region_pseudocount)
            .context("regional alternate count is smaller than its pseudocount")?;
        result.n = result
            .n
            .checked_sub(total_pseudocount)
            .context("regional depth is smaller than its pseudocount")?;
    }
    Ok(())
}

fn analyze_prepared(
    prepared: PreparedAnalysis,
    config: &AnalysisConfig,
    parameters: DispersionParameters,
    exact_snv_pvalues: bool,
) -> Result<AnalysisOutput> {
    let n_observations = prepared.variants.len();
    let mut results = test_fixed_dispersion(
        prepared.variants,
        prepared.effective_phased,
        parameters,
        exact_snv_pvalues,
        config.pseudocount,
        prepared.numeric_policy,
    )?;
    remove_result_pseudocounts(&mut results, config.pseudocount)?;

    Ok(AnalysisOutput {
        numeric_policy: prepared.numeric_policy,
        results,
        rho: parameters.rho(),
        linear_params: parameters.linear_params(),
        linear_depth_center: parameters
            .linear_depth_standardization()
            .map(|standardization| standardization.0),
        linear_depth_scale: parameters
            .linear_depth_standardization()
            .map(|standardization| standardization.1),
        n_observations,
        effective_phased: prepared.effective_phased,
    })
}

/// Fit only the balanced-null nuisance parameters for one independent table.
pub fn fit_imbalance_dispersion(
    variants: Vec<VariantCounts>,
    config: &AnalysisConfig,
) -> Result<DispersionFit> {
    let prepared = prepare_analysis(variants, config)?;
    if prepared.variants.is_empty() {
        anyhow::bail!("no variants passed the count threshold for dispersion fitting");
    }

    match config.method {
        AnalysisMethod::Single => eprintln!("Optimizing dispersion parameter..."),
        AnalysisMethod::Linear => eprintln!("Optimizing linear dispersion parameters..."),
    }
    let parameters = fit_dispersion_parameters(
        &prepared.variants,
        config.method,
        config.pseudocount,
        prepared.numeric_policy,
    )?;
    match parameters {
        DispersionParameters::Single { rho } => eprintln!("  Dispersion: {rho:.6}"),
        DispersionParameters::Linear {
            d1,
            d2,
            depth_center,
            depth_scale,
        } => {
            eprintln!(
                "  d1 = {d1:.6}, d2 = {d2:.6}, depth center = {depth_center:.6}, depth scale = {depth_scale:.6}"
            )
        }
    }
    Ok(DispersionFit {
        numeric_policy: prepared.numeric_policy,
        parameters,
        n_observations: prepared.variants.len(),
    })
}

/// Test effects with nuisance parameters supplied by a separate fitting run.
pub fn analyze_imbalance_with_fixed_dispersion(
    variants: Vec<VariantCounts>,
    config: &AnalysisConfig,
    parameters: DispersionParameters,
    exact_snv_pvalues: bool,
) -> Result<AnalysisOutput> {
    let parameters = parameters.validate_for(config.method)?;
    let prepared = prepare_analysis(variants, config)?;
    analyze_prepared(prepared, config, parameters, exact_snv_pvalues)
}

pub fn analyze_imbalance_detailed(
    variants: Vec<VariantCounts>,
    config: &AnalysisConfig,
) -> Result<AnalysisOutput> {
    let prepared = prepare_analysis(variants, config)?;
    let n_observations = prepared.variants.len();
    if n_observations == 0 {
        return Ok(AnalysisOutput {
            numeric_policy: prepared.numeric_policy,
            results: vec![],
            rho: None,
            linear_params: None,
            linear_depth_center: None,
            linear_depth_scale: None,
            n_observations,
            effective_phased: prepared.effective_phased,
        });
    }

    match config.method {
        AnalysisMethod::Single => eprintln!("Optimizing dispersion parameter..."),
        AnalysisMethod::Linear => eprintln!("Optimizing linear dispersion parameters..."),
    }
    let parameters = fit_dispersion_parameters(
        &prepared.variants,
        config.method,
        config.pseudocount,
        prepared.numeric_policy,
    )?;
    match parameters {
        DispersionParameters::Single { rho } => eprintln!("  Dispersion: {rho:.6}"),
        DispersionParameters::Linear {
            d1,
            d2,
            depth_center,
            depth_scale,
        } => {
            eprintln!(
                "  d1 = {d1:.6}, d2 = {d2:.6}, depth center = {depth_center:.6}, depth scale = {depth_scale:.6}"
            )
        }
    }
    analyze_prepared(prepared, config, parameters, false)
}

#[allow(dead_code)]
pub fn analyze_imbalance(
    variants: Vec<VariantCounts>,
    config: &AnalysisConfig,
) -> Result<Vec<ImbalanceResult>> {
    Ok(analyze_imbalance_detailed(variants, config)?.results)
}

// ============================================================================
// Stage 9D.1: Experimental Opt-In Exposure-Offset Beta-Binomial Inference
// ============================================================================

#[derive(Debug, Clone)]
pub struct OffsetImbalanceResult {
    pub base: ImbalanceResult,
    pub pval_marg: f64,
    pub fdr_pval_marg: f64,
    pub pval_sup: f64,
    pub fdr_pval_sup: f64,
}

const GH9_X_PHYS: [f64; 9] = [
    -3.190_993_201_781_527_6,
    -2.266_580_584_531_843,
    -1.468_553_289_216_668,
    -0.723_551_018_752_837_6,
    0.0,
    0.723_551_018_752_837_6,
    1.468_553_289_216_668,
    2.266_580_584_531_843,
    3.190_993_201_781_527_6,
];

const GH9_W_OVER_SQRT_PI: [f64; 9] = [
    0.000_039_606_977_263_264_38 / 1.772_453_850_905_516,
    0.004_943_624_275_536_947 / 1.772_453_850_905_516,
    0.088_474_527_394_376_57 / 1.772_453_850_905_516,
    0.432_651_559_002_555_75 / 1.772_453_850_905_516,
    0.720_235_215_606_051 / 1.772_453_850_905_516,
    0.432_651_559_002_555_75 / 1.772_453_850_905_516,
    0.088_474_527_394_376_57 / 1.772_453_850_905_516,
    0.004_943_624_275_536_947 / 1.772_453_850_905_516,
    0.000_039_606_977_263_264_38 / 1.772_453_850_905_516,
];

const BERGER_BOOS_GAMMA: f64 = 1.0e-6;
const BERGER_BOOS_Z_HALF: f64 = 4.891_638_475_690_984; // Phi^-1(1 - 0.5e-6)

/// Cancellation-free `(p_ref, q_alt)` for biological REF fraction `theta_ref`, biological ALT
/// fraction `theta_alt` (`theta_ref + theta_alt == 1`), and capture ratio `eta = s_ALT / s_REF > 0`.
/// Applies `-ln(eta)` to `ref_count` (`p_ref = theta_ref / (theta_ref + theta_alt * eta)`).
#[inline]
pub fn offset_ref_alt_probs(theta_ref: f64, theta_alt: f64, eta: f64) -> (f64, f64) {
    let tr = theta_ref.clamp(1.0e-12, 1.0 - 1.0e-12);
    let ta = theta_alt.clamp(1.0e-12, 1.0 - 1.0e-12);
    let e_pos = eta.clamp(1.0e-6, 1.0e6);
    let u = tr;
    let v = ta * e_pos;
    let denom = u + v;
    (u / denom, v / denom)
}

#[inline]
fn offset_variant_ll_cont(
    raw_ref: u32,
    raw_alt: u32,
    pseudocount: f64,
    eta_pc: f64,
    theta_ref: f64,
    theta_alt: f64,
    eta_eval: f64,
    rho: f64,
) -> f64 {
    let e_pc = eta_pc.clamp(1.0e-6, 1.0e6);
    let e_pos = eta_eval.clamp(1.0e-6, 1.0e6);
    let pc = pseudocount.max(0.0);
    // Regularized counts `(r_tilde, a_tilde)` are fixed by the point estimate `eta_pc` so the data
    // normalization constant never varies with latent quadrature/Berger-Boos shifts `z`!
    let r_tilde = (raw_ref as f64) + (2.0 * pc) / (1.0 + e_pc);
    let a_tilde = (raw_alt as f64) + (2.0 * pc * e_pc) / (1.0 + e_pc);
    let n_tilde = r_tilde + a_tilde;
    if n_tilde <= 0.0 {
        return 0.0;
    }
    let rho_c = clamp_rho(rho);
    let m_shape = (1.0 - rho_c) / rho_c;
    let (p_ref, q_alt) = offset_ref_alt_probs(theta_ref, theta_alt, e_pos);
    let alpha = (p_ref * m_shape).max(1.0e-12);
    let beta = (q_alt * m_shape).max(1.0e-12);
    betabinom_logpmf_cont(r_tilde, n_tilde, alpha, beta).unwrap_or(f64::NEG_INFINITY)
}

/// Mode-centered adaptive 9-node Gauss-Hermite log-marginal integral
/// `ln \int_{-\infty}^{\infty} exp(ll_fn(z)) * phi(z) dz`.
fn adaptive_gh9_log_marginal<F>(ll_fn: F) -> f64
where
    F: Fn(f64) -> f64,
{
    let log_joint = |z: f64| -> f64 { ll_fn(z) - 0.5 * z * z };
    let z_star = scipy_bounded_minimize(|z| -log_joint(z), -6.0, 6.0, 1.0e-4, 80).unwrap_or(0.0);
    let f0 = log_joint(z_star);
    if !f0.is_finite() {
        return f64::NEG_INFINITY;
    }
    let eps = 1.0e-3;
    let fp = log_joint(z_star + eps);
    let fm = log_joint(z_star - eps);
    let neg_d2 = if fp.is_finite() && fm.is_finite() {
        (-(fp - 2.0 * f0 + fm) / (eps * eps)).clamp(1.0, 1.0e6)
    } else {
        1.0
    };
    let s = 1.0 / neg_d2.sqrt();
    let sqrt2 = std::f64::consts::SQRT_2;

    let mut log_terms = [f64::NEG_INFINITY; 9];
    let mut max_t = f64::NEG_INFINITY;
    for k in 0..9 {
        let xk = GH9_X_PHYS[k];
        let z = z_star + s * sqrt2 * xk;
        let val = log_joint(z) + xk * xk + GH9_W_OVER_SQRT_PI[k].ln();
        log_terms[k] = val;
        if val > max_t {
            max_t = val;
        }
    }
    if !max_t.is_finite() {
        return f64::NEG_INFINITY;
    }
    let mut sum_exp = 0.0_f64;
    for &lt in &log_terms {
        if lt.is_finite() {
            sum_exp += (lt - max_t).exp();
        }
    }
    s.ln() + max_t + sum_exp.ln()
}

fn split_minimize_theta<F>(nll_fn: F) -> (f64, f64)
where
    F: Fn(f64) -> f64,
{
    let mut best_th = 0.5_f64;
    let mut best_nll = nll_fn(0.5);
    if let Ok(th_lo) = scipy_bounded_minimize(&nll_fn, 1.0e-6, 0.5, 1.0e-5, 250) {
        let v_lo = nll_fn(th_lo);
        if v_lo < best_nll {
            best_nll = v_lo;
            best_th = th_lo;
        }
    }
    if let Ok(th_hi) = scipy_bounded_minimize(&nll_fn, 0.5, 1.0 - 1.0e-6, 1.0e-5, 250) {
        let v_hi = nll_fn(th_hi);
        if v_hi < best_nll {
            best_nll = v_hi;
            best_th = th_hi;
        }
    }
    (-best_nll, best_th)
}

/// Evaluates a single variant `(ref_count, alt_count)` under capture ratio `eta = s_ALT / s_REF`
/// and log-scale uncertainty `se_log_eta`, returning `(pval_plugin, pval_marg, pval_sup, theta_alt_hat)`.
pub fn evaluate_offset_betabinom_single(
    ref_count: u32,
    alt_count: u32,
    eta: f64,
    se_log_eta: f64,
    rho: f64,
    pseudocount: f64,
) -> Result<(f64, f64, f64, f64)> {
    let chi2 = ChiSquared::new(1.0).context("chi2(1)")?;
    let e_hat = eta.clamp(1.0e-6, 1.0e6);
    let log_eta_hat = e_hat.ln();
    let sig = se_log_eta.max(0.0);

    let lrt_and_theta_at_log_eta = |log_e: f64| -> (f64, f64, f64, f64) {
        let e_cur = log_e.exp();
        let null_ll = offset_variant_ll_cont(
            ref_count,
            alt_count,
            pseudocount,
            e_hat,
            0.5,
            0.5,
            e_cur,
            rho,
        );
        let (alt_ll, th_alt) = split_minimize_theta(|th_a: f64| {
            -offset_variant_ll_cont(
                ref_count,
                alt_count,
                pseudocount,
                e_hat,
                1.0 - th_a,
                th_a,
                e_cur,
                rho,
            )
        });
        let lrt = (2.0 * (alt_ll - null_ll)).max(0.0);
        (lrt, th_alt, null_ll, alt_ll)
    };

    let (lrt_plug, theta_alt_hat, _, _) = lrt_and_theta_at_log_eta(log_eta_hat);
    let pval_plugin = chi2.sf(lrt_plug);

    if sig <= 1.0e-12 {
        return Ok((pval_plugin, pval_plugin, pval_plugin, theta_alt_hat));
    }

    // 1) Mode-centered 9-node Gauss-Hermite marginal LRT p-value (`pval_marg`):
    let null_ll_marg = adaptive_gh9_log_marginal(|z| {
        let e_z = (log_eta_hat + sig * z).exp();
        offset_variant_ll_cont(ref_count, alt_count, pseudocount, e_hat, 0.5, 0.5, e_z, rho)
    });
    let (alt_ll_marg, _) = split_minimize_theta(|th_a: f64| {
        -adaptive_gh9_log_marginal(|z| {
            let e_z = (log_eta_hat + sig * z).exp();
            offset_variant_ll_cont(
                ref_count,
                alt_count,
                pseudocount,
                e_hat,
                1.0 - th_a,
                th_a,
                e_z,
                rho,
            )
        })
    });
    let lrt_marg = (2.0 * (alt_ll_marg - null_ll_marg)).max(0.0);
    let pval_marg = chi2.sf(lrt_marg);

    // 2) Berger-Boos (`gamma = 1e-6`) supremum p-value over `C_{1-gamma} = [log_eta_hat +- z_{gamma/2} * sig]`:
    // `[MEDIUM-4]` Fix: Evaluate exact regularized & unregularized log-odds roots plus 1D Brent minimization
    // on `[lo_d, hi_d]` so interior `LRT == 0` is caught under every `pseudocount >= 0`!
    let lo_d = log_eta_hat - BERGER_BOOS_Z_HALF * sig;
    let hi_d = log_eta_hat + BERGER_BOOS_Z_HALF * sig;
    let pc = pseudocount.max(0.0);
    let r_tilde = (ref_count as f64) + (2.0 * pc) / (1.0 + e_hat);
    let a_tilde = (alt_count as f64) + (2.0 * pc * e_hat) / (1.0 + e_hat);
    let reg_log_odds = if r_tilde > 0.0 && a_tilde > 0.0 {
        (a_tilde / r_tilde).ln()
    } else {
        log_eta_hat
    };
    let l_lo = lrt_and_theta_at_log_eta(lo_d).0;
    let l_hi = lrt_and_theta_at_log_eta(hi_d).0;
    let mut min_lrt_bb = lrt_plug.min(l_lo).min(l_hi);
    if (lo_d..=hi_d).contains(&reg_log_odds) {
        min_lrt_bb = min_lrt_bb.min(lrt_and_theta_at_log_eta(reg_log_odds).0);
    }
    if ref_count > 0 && alt_count > 0 {
        let emp_lo = (alt_count as f64 / ref_count as f64).ln();
        if (lo_d..=hi_d).contains(&emp_lo) {
            min_lrt_bb = min_lrt_bb.min(lrt_and_theta_at_log_eta(emp_lo).0);
        }
    }
    if min_lrt_bb > 1.0e-12 {
        if let Ok(d_opt) =
            scipy_bounded_minimize(|d| lrt_and_theta_at_log_eta(d).0, lo_d, hi_d, 1.0e-4, 60)
        {
            min_lrt_bb = min_lrt_bb.min(lrt_and_theta_at_log_eta(d_opt).0);
        }
    }
    let pval_sup = (chi2.sf(min_lrt_bb) + BERGER_BOOS_GAMMA).min(1.0);

    Ok((pval_plugin, pval_marg, pval_sup, theta_alt_hat))
}

/// Experimental opt-in region/variant analysis with per-variant `(eta_i, se_log_eta_i)` capture offsets.
/// Default `--capture-offset-mode none` never calls this function and remains `0`-ULP untouched.
pub fn analyze_imbalance_with_offset(
    variants: Vec<VariantCounts>,
    offsets: Vec<(f64, f64)>,
    config: &AnalysisConfig,
) -> Result<Vec<OffsetImbalanceResult>> {
    if variants.len() != offsets.len() {
        anyhow::bail!("variants and offsets must have identical length");
    }
    let mut kept_vars = Vec::with_capacity(variants.len());
    let mut kept_offs = Vec::with_capacity(variants.len());
    let mut dedup_seen: HashSet<DedupeKey> = HashSet::new();

    for (v, off) in variants.into_iter().zip(offsets) {
        let raw_n = checked_depth(&v)?;
        if raw_n < config.min_count {
            continue;
        }
        if config.phased {
            validate_phased_gt(&v)?;
        }
        let key = DedupeKey {
            chrom: v.chrom.clone(),
            pos: v.pos,
            ref_allele: v.ref_allele.clone(),
            alt_allele: v.alt_allele.clone(),
            region: v.region.clone(),
            ref_count: v.ref_count,
            alt_count: v.alt_count,
            n: raw_n,
            gt: if config.phased { v.gt } else { None },
        };
        if dedup_seen.insert(key) {
            kept_vars.push(v);
            kept_offs.push((off.0.clamp(1.0e-6, 1.0e6), off.1.max(0.0)));
        }
    }
    if kept_vars.is_empty() {
        return Ok(Vec::new());
    }

    let pc_f = config.pseudocount as f64;
    // Pure-SNV-anchored technical dispersion `rho_tech` when >= 20 pure SNVs (`eta == 1.0`) exist,
    // else offset-null dispersion across all retained rows:
    let snv_idxs: Vec<usize> = (0..kept_vars.len())
        .filter(|&i| {
            let v = &kept_vars[i];
            let is_snv = v
                .ref_allele
                .as_deref()
                .zip(v.alt_allele.as_deref())
                .is_some_and(|(r, a)| r.len() == 1 && a.len() == 1);
            is_snv && (kept_offs[i].0 - 1.0).abs() < 1.0e-9
        })
        .collect();
    let fit_idxs: Vec<usize> = if snv_idxs.len() >= 20 {
        snv_idxs
    } else {
        (0..kept_vars.len()).collect()
    };

    let disp_params = match config.method {
        AnalysisMethod::Single => {
            let obj = |rho: f64| -> f64 {
                let mut sum = 0.0;
                for &i in &fit_idxs {
                    let ll = offset_variant_ll_cont(
                        kept_vars[i].ref_count,
                        kept_vars[i].alt_count,
                        pc_f,
                        kept_offs[i].0,
                        0.5,
                        0.5,
                        kept_offs[i].0,
                        rho,
                    );
                    if !ll.is_finite() {
                        return f64::INFINITY;
                    }
                    sum -= ll;
                }
                sum
            };
            let rho = scipy_bounded_minimize(obj, 0.0, 1.0, 1.0e-5, 500)?;
            DispersionParameters::Single { rho }
        }
        AnalysisMethod::Linear => {
            let obj = |p: [f64; 2]| -> f64 {
                let (d1, d2) = (p[0], p[1]);
                if !d1.is_finite() || !d2.is_finite() {
                    return f64::INFINITY;
                }
                let mut sum = 0.0;
                for &i in &fit_idxs {
                    let n_adj =
                        (kept_vars[i].ref_count + kept_vars[i].alt_count) as f64 + 2.0 * pc_f;
                    let rho = clamp_rho(expit((d1 + n_adj * d2).clamp(-10.0, 10.0)));
                    let ll = offset_variant_ll_cont(
                        kept_vars[i].ref_count,
                        kept_vars[i].alt_count,
                        pc_f,
                        kept_offs[i].0,
                        0.5,
                        0.5,
                        kept_offs[i].0,
                        rho,
                    );
                    if !ll.is_finite() {
                        return f64::INFINITY;
                    }
                    sum -= ll;
                }
                sum
            };
            let (d1, d2) = nelder_mead_2d(obj, [0.0, 0.0], 1.0e-4, 400)?;
            DispersionParameters::Linear {
                d1,
                d2,
                depth_center: -2.0 * pc_f,
                depth_scale: 1.0,
            }
        }
    };

    let rho_vec: Vec<f64> = kept_vars
        .iter()
        .map(|v| disp_params.rho_at_depth(v.ref_count + v.alt_count))
        .collect();

    let mut region_map: HashMap<String, Vec<usize>> = HashMap::new();
    for (i, v) in kept_vars.iter().enumerate() {
        region_map.entry(v.region.clone()).or_default().push(i);
    }

    let chi2 = ChiSquared::new(1.0).context("chi2(1)")?;
    let raw_results: Result<Vec<OffsetImbalanceResult>> = region_map
        .par_iter()
        .map(|(region, indices)| -> Result<OffsetImbalanceResult> {
            let total_ref =
                checked_region_sum(indices.iter().map(|&i| kept_vars[i].ref_count), region)?;
            let total_alt =
                checked_region_sum(indices.iter().map(|&i| kept_vars[i].alt_count), region)?;
            let total_n = checked_region_sum([total_ref, total_alt].into_iter(), region)?;

            let all_gt = indices.iter().all(|&i| kept_vars[i].gt.is_some());
            let flip0 = kept_vars[indices[0]].gt.unwrap_or(0) > 0;

            // Per-variant log-likelihood contribution at biological Haplotype-0 fraction `th_h0`
            // and variant-specific standard normal shift `z_var` (`[CRITICAL-2B]` Fix: never tie
            // distinct variants to a single comonotonic `u_z`!):
            let variant_ll_at = |pos_in_region: usize, th_h0: f64, z_var: f64| -> f64 {
                let idx = indices[pos_in_region];
                let (eta_i, se_i) = kept_offs[idx];
                let eta_z = (eta_i.ln() + z_var * se_i).exp();
                if config.phased && all_gt {
                    let g_raw = kept_vars[idx].gt.unwrap_or(0);
                    let g_norm = if flip0 { 1 - g_raw } else { g_raw };
                    let (th_ref, th_alt) = if g_norm == 0 {
                        (th_h0, 1.0 - th_h0)
                    } else {
                        (1.0 - th_h0, th_h0)
                    };
                    offset_variant_ll_cont(
                        kept_vars[idx].ref_count,
                        kept_vars[idx].alt_count,
                        pc_f,
                        eta_i,
                        th_ref,
                        th_alt,
                        eta_z,
                        rho_vec[idx],
                    )
                } else if pos_in_region == 0 {
                    offset_variant_ll_cont(
                        kept_vars[idx].ref_count,
                        kept_vars[idx].alt_count,
                        pc_f,
                        eta_i,
                        th_h0,
                        1.0 - th_h0,
                        eta_z,
                        rho_vec[idx],
                    )
                } else {
                    let lp_cis = offset_variant_ll_cont(
                        kept_vars[idx].ref_count,
                        kept_vars[idx].alt_count,
                        pc_f,
                        eta_i,
                        th_h0,
                        1.0 - th_h0,
                        eta_z,
                        rho_vec[idx],
                    );
                    let lp_trans = offset_variant_ll_cont(
                        kept_vars[idx].ref_count,
                        kept_vars[idx].alt_count,
                        pc_f,
                        eta_i,
                        1.0 - th_h0,
                        th_h0,
                        eta_z,
                        rho_vec[idx],
                    );
                    (0.5_f64).ln() + logaddexp(lp_cis, lp_trans)
                }
            };

            let plug_region_ll = |th_h0: f64| -> f64 {
                (0..indices.len())
                    .map(|j| variant_ll_at(j, th_h0, 0.0))
                    .sum()
            };

            let null_ll = plug_region_ll(0.5);
            let (alt_ll, mu) = split_minimize_theta(|th_h0| -plug_region_ll(th_h0));
            let lrt = (2.0 * (alt_ll - null_ll)).max(0.0);
            let pval = chi2.sf(lrt);

            let uncert_count = indices
                .iter()
                .filter(|&&i| kept_offs[i].1 > 1.0e-12)
                .count();
            let (pval_marg, pval_sup) = if uncert_count == 0 {
                (pval, pval)
            } else {
                // 1) Exact factorized k-dimensional Gauss-Hermite marginal LRT (`O(k)` 1D integrals):
                let marg_region_ll = |th_h0: f64| -> f64 {
                    (0..indices.len())
                        .map(|j| {
                            if kept_offs[indices[j]].1 <= 1.0e-12 {
                                variant_ll_at(j, th_h0, 0.0)
                            } else {
                                adaptive_gh9_log_marginal(|z_j| variant_ll_at(j, th_h0, z_j))
                            }
                        })
                        .sum()
                };
                let null_m = marg_region_ll(0.5);
                let (alt_m, _) = split_minimize_theta(|th_h0| -marg_region_ll(th_h0));
                let lrt_m = (2.0 * (alt_m - null_m)).max(0.0);
                let pm = chi2.sf(lrt_m);

                // 2) Exact Bonferroni-hypercube `[-z_{gamma/(2k)}, +z_{gamma/(2k)}]^k` Berger-Boos `pval_sup`:
                let std_norm = Normal::new(0.0, 1.0).context("std normal")?;
                let z_bb = if uncert_count == 1 {
                    BERGER_BOOS_Z_HALF
                } else {
                    std_norm.inverse_cdf(1.0 - 0.5 * BERGER_BOOS_GAMMA / (uncert_count as f64))
                };
                let min_lrt = if uncert_count == 1 {
                    let j_u = (0..indices.len())
                        .find(|&j| kept_offs[indices[j]].1 > 1.0e-12)
                        .unwrap_or(0);
                    let fixed_others = |th_h0: f64| -> f64 {
                        (0..indices.len())
                            .filter(|&j| j != j_u)
                            .map(|j| variant_ll_at(j, th_h0, 0.0))
                            .sum()
                    };
                    let lrt_1d = |z_u: f64| -> f64 {
                        let n0 = fixed_others(0.5) + variant_ll_at(j_u, 0.5, z_u);
                        let (a1, _) = split_minimize_theta(|th_h0| {
                            -(fixed_others(th_h0) + variant_ll_at(j_u, th_h0, z_u))
                        });
                        (2.0 * (a1 - n0)).max(0.0)
                    };
                    let u_opt =
                        scipy_bounded_minimize(lrt_1d, -z_bb, z_bb, 1.0e-3, 60).unwrap_or(0.0);
                    lrt.min(lrt_1d(-z_bb)).min(lrt_1d(z_bb)).min(lrt_1d(u_opt))
                } else {
                    // Separable saddle-point lower bound `max_{th_h0} sum_j min_{z_j in [-z_bb, z_bb]} 2*(ll_j(th_h0, z_j) - ll_j(0.5, z_j))`:
                    let min_var_lrt_contrib = |j: usize, th_h0: f64| -> f64 {
                        if kept_offs[indices[j]].1 <= 1.0e-12 {
                            return 2.0
                                * (variant_ll_at(j, th_h0, 0.0) - variant_ll_at(j, 0.5, 0.0));
                        }
                        let diff_fn = |z_j: f64| -> f64 {
                            2.0 * (variant_ll_at(j, th_h0, z_j) - variant_ll_at(j, 0.5, z_j))
                        };
                        let v0 = diff_fn(0.0).min(diff_fn(-z_bb)).min(diff_fn(z_bb));
                        if let Ok(zo) = scipy_bounded_minimize(diff_fn, -z_bb, z_bb, 1.0e-3, 40) {
                            v0.min(diff_fn(zo))
                        } else {
                            v0
                        }
                    };
                    let (max_min_lrt, _) = split_minimize_theta(|th_h0| {
                        let s: f64 = (0..indices.len())
                            .map(|j| min_var_lrt_contrib(j, th_h0))
                            .sum();
                        -s
                    });
                    max_min_lrt.max(0.0).min(lrt)
                };
                let ps = (chi2.sf(min_lrt) + BERGER_BOOS_GAMMA).min(1.0);
                (pm, ps)
            };

            Ok(OffsetImbalanceResult {
                base: ImbalanceResult {
                    region: region.clone(),
                    ref_count: total_ref,
                    alt_count: total_alt,
                    n: total_n,
                    snp_count: indices.len(),
                    null_ll,
                    alt_ll,
                    mu,
                    lrt,
                    pval,
                    fdr_pval: 0.0,
                },
                pval_marg,
                fdr_pval_marg: 0.0,
                pval_sup,
                fdr_pval_sup: 0.0,
            })
        })
        .collect();

    let mut out = raw_results?;
    out.sort_by(|a, b| a.base.region.cmp(&b.base.region));
    let pvals: Vec<f64> = out.iter().map(|r| r.base.pval).collect();
    let pvals_m: Vec<f64> = out.iter().map(|r| r.pval_marg).collect();
    let pvals_s: Vec<f64> = out.iter().map(|r| r.pval_sup).collect();
    let fdrs = fdr_correction(&pvals);
    let fdrs_m = fdr_correction(&pvals_m);
    let fdrs_s = fdr_correction(&pvals_s);
    for (((r, &q), &qm), &qs) in out
        .iter_mut()
        .zip(fdrs.iter())
        .zip(fdrs_m.iter())
        .zip(fdrs_s.iter())
    {
        r.base.fdr_pval = q;
        r.fdr_pval_marg = qm;
        r.fdr_pval_sup = qs;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn centered_dispersion_null_ratio() {
        // At depth two, the balanced likelihood ratio is 1-rho and
        // either homoallelic ratio is 1+rho.
        for r in [0.0_f64, 1e-10, 0.005, 0.5, 0.99] {
            assert!((null_log_ratio(&[1], &[2], 2, r) - (-r).ln_1p()).abs() < 1e-14);
            for k in [0, 2] {
                assert!((null_log_ratio(&[k], &[2], 2, r) - r.ln_1p()).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn test_opt_prob() {
        // Test beta-binomial likelihood calculation
        let result = opt_prob(0.5, 0.1, 10, 20).unwrap();
        assert!(result.is_finite());
        assert!(result > 0.0); // Negative log-likelihood should be positive
    }

    #[test]
    fn test_opt_prob_rho_boundary_zero() {
        // Issue #228: rho=0 should not cause division by zero
        let result = opt_prob(0.5, 0.0, 10, 20).unwrap();
        assert!(
            result.is_finite(),
            "rho=0 should produce finite result after clamping"
        );
        assert!(!result.is_nan(), "rho=0 should not produce NaN");
    }

    #[test]
    fn test_opt_prob_rho_boundary_one() {
        // Issue #228: rho=1 should not produce zero alpha/beta
        let result = opt_prob(0.5, 1.0, 10, 20).unwrap();
        assert!(
            result.is_finite(),
            "rho=1 should produce finite result after clamping"
        );
        assert!(!result.is_nan(), "rho=1 should not produce NaN");
    }

    #[test]
    fn test_opt_prob_rho_near_boundaries() {
        // Test values very close to boundaries
        for rho in [1e-15, 1e-12, 1e-10, 0.999999999, 0.9999999999999] {
            let result = opt_prob(0.5, rho, 10, 20).unwrap();
            assert!(result.is_finite(), "rho={rho} should produce finite result");
        }
    }

    #[test]
    fn test_clamp_rho() {
        // Test clamping function directly
        assert!((clamp_rho(0.0) - RHO_EPSILON).abs() < 1e-15);
        assert!((clamp_rho(1.0) - (1.0 - RHO_EPSILON)).abs() < 1e-15);
        assert!((clamp_rho(0.5) - 0.5).abs() < 1e-15);
        assert!((clamp_rho(-1.0) - RHO_EPSILON).abs() < 1e-15);
        assert!((clamp_rho(2.0) - (1.0 - RHO_EPSILON)).abs() < 1e-15);
        assert_eq!(clamp_rho(1e-12), 1e-12);
        assert_eq!(clamp_rho(1.0 - 1e-12), 1.0 - 1e-12);
    }

    #[test]
    fn test_standardized_linear_predictor_is_algebraically_equivalent() {
        let raw_intercept = -4.0;
        let raw_slope = 0.02;
        let depth_center = 20.0;
        let depth_scale = 5.0;
        let parameters = DispersionParameters::Linear {
            d1: raw_intercept + raw_slope * depth_center,
            d2: raw_slope * depth_scale,
            depth_center,
            depth_scale,
        };

        for depth in [0, 10, 20, 40, 100] {
            let expected = clamp_rho(expit(raw_intercept + raw_slope * depth as f64));
            assert!((parameters.rho_at_depth(depth) - expected).abs() < 1e-15);
        }
    }

    #[test]
    fn test_expit_matches_scipy_expression() {
        for (x, expected) in [
            (-0.7, 0.3318122278318339),
            (-2.3, 0.09112296101485616),
            (-2.5, 0.07585818002124355),
        ] {
            assert_eq!(expit(x), expected);
        }
        assert_eq!(expit(-1000.0), 0.0);
        assert_eq!(expit(1000.0), 1.0);
    }

    #[test]
    fn test_linear_prediction_is_not_clipped_at_fit_guard() {
        let parameters = DispersionParameters::Linear {
            d1: 0.0,
            d2: 12.0,
            depth_center: 0.0,
            depth_scale: 1.0,
        };
        assert!((parameters.rho_at_depth(1) - expit(12.0)).abs() < 1e-15);
    }

    #[test]
    fn test_fdr_correction() {
        let pvals = vec![0.01, 0.05, 0.1, 0.5];
        let fdr = fdr_correction(&pvals);

        // FDR-adjusted p-values should be >= original
        for (orig, adj) in pvals.iter().zip(fdr.iter()) {
            assert!(adj >= orig);
        }
    }

    #[test]
    fn test_linear_real_optimizer_trace() {
        let counts = [6, 10, 3, 11, 1, 8];
        let depths = [12, 27, 13, 14, 15, 12];
        let parameters = DispersionParameters::Linear {
            d1: -2.5581565149445686,
            d2: -0.011773137230599792,
            depth_center: 0.0,
            depth_scale: 1.0,
        };
        let rho: Vec<_> = depths
            .iter()
            .map(|n| parameters.rho_at_depth(n - 2))
            .collect();
        for mu in [0.3819660112501051, 0.6180339887498948] {
            let forward: Vec<_> = counts
                .iter()
                .zip(&depths)
                .zip(&rho)
                .map(|((&k, &n), &r)| -opt_prob(mu, r, k, n).unwrap())
                .collect();
            let reverse: Vec<_> = counts
                .iter()
                .zip(&depths)
                .zip(&rho)
                .map(|((&k, &n), &r)| -opt_prob(1.0 - mu, r, k, n).unwrap())
                .collect();
            eprintln!("mu={mu:.17}, rho={rho:?}, forward={forward:?}, reverse={reverse:?}");
        }
        let objective = |mu| {
            optimize_prob_unphased_dp(mu, &rho, counts[0], depths[0], &counts[1..], &depths[1..])
                .unwrap()
        };
        let mut evaluations = Vec::new();
        let mu = scipy_bounded_minimize_traced(
            objective,
            0.0,
            1.0,
            1e-5,
            500,
            |x, fx, a, b, accepted| evaluations.push((x, fx, a, b, accepted)),
        )
        .unwrap();
        eprintln!("linear fixed-rho mu={mu:.17}, trace={evaluations:?}");
        // Independently executed archived Python at these exact fixed parameters:
        // Linux (glibc libm) and macOS arm64/SciPy 1.13.1 respectively.
        // Preserve both raw reference outcomes, rather than accepting a flip.
        let expected_mu = if cfg!(target_os = "linux") {
            0.6928487541708976
        } else {
            0.3071512458291038
        };
        assert!((mu - expected_mu).abs() < 5e-5);
    }

    #[test]
    fn test_real_unphased_optimizer_trace_matches_python_basin() {
        // Archived SciPy 1.13.1 outcomes, fixed nuisance to isolate arithmetic.
        let examples = [
            (vec![7, 5], vec![14, 18], 0.41804483019409894),
            (
                vec![5, 9, 2, 10, 0, 7],
                vec![10, 25, 11, 12, 13, 10],
                0.2550470457103756,
            ),
        ];
        for (ref_counts, depths, expected_mu) in examples {
            let rho = [0.03295621518540146];
            let objective = |mu| {
                optimize_prob_unphased_dp(
                    mu,
                    &rho,
                    ref_counts[0],
                    depths[0],
                    &ref_counts[1..],
                    &depths[1..],
                )
                .unwrap()
            };
            let mut evaluations = Vec::new();
            let mu = scipy_bounded_minimize_traced(
                objective,
                0.0,
                1.0,
                1e-5,
                500,
                |x, fx, a, b, accepted| evaluations.push((x, fx, a, b, accepted)),
            )
            .unwrap();
            assert!(
                (mu - expected_mu).abs() < 5e-5,
                "mu={mu}, trace={evaluations:?}"
            );
            assert!((evaluations[0].0 - 0.3819660112501051).abs() < 1e-15);
            assert!((evaluations[1].0 - 0.6180339887498948).abs() < 1e-15);
            eprintln!("fixed-rho optimizer mu={mu:.17}, trace={evaluations:?}");
        }
    }

    #[test]
    fn test_scipy_bounded_minimize_interior_solution() {
        // Test optimization on simple quadratic
        let f = |x: f64| (x - 0.7).powi(2);
        let min = scipy_bounded_minimize(f, 0.0, 1.0, 1e-5, 500).unwrap();
        assert!((min - 0.7).abs() < 1e-5);
    }

    #[test]
    fn test_scipy_bounded_minimize_preserves_near_zero_solution() {
        let minimum = scipy_bounded_minimize(|rho| rho, 0.0, 1.0, 1e-5, 500).unwrap();
        let scipy_boundary = 5.9608609865491405e-6;
        assert!((minimum - scipy_boundary).abs() < 1e-15);
        assert!(minimum < 0.001);
    }

    #[test]
    fn test_optimize_prob_unphased_dp_single_position() {
        // Test with only first position (no subsequent positions)
        let disp = vec![0.1];
        let result = optimize_prob_unphased_dp(0.5, &disp, 10, 20, &[], &[]).unwrap();
        // Should just return first_ll from opt_prob
        let expected = opt_prob(0.5, 0.1, 10, 20).unwrap();
        assert!(
            (result - expected).abs() < 1e-10,
            "Single position: result={result}, expected={expected}"
        );
    }

    #[test]
    fn test_optimize_prob_unphased_dp_multiple_positions() {
        // Test with multiple positions
        let disp = vec![0.1];
        let phase_ref = vec![8, 12];
        let phase_n = vec![20, 25];
        let result = optimize_prob_unphased_dp(0.5, &disp, 10, 20, &phase_ref, &phase_n).unwrap();
        // Result should be finite and positive
        assert!(result.is_finite(), "Result should be finite");
        assert!(result > 0.0, "Negative log-likelihood should be positive");
    }

    #[test]
    fn test_optimize_prob_unphased_dp_per_variant_disp() {
        // Test with per-variant dispersion (linear model)
        let disp = vec![0.1, 0.15, 0.2]; // first pos: 0.1, subsequent: [0.15, 0.2]
        let phase_ref = vec![8, 12];
        let phase_n = vec![20, 25];
        let result = optimize_prob_unphased_dp(0.5, &disp, 10, 20, &phase_ref, &phase_n).unwrap();
        assert!(
            result.is_finite(),
            "Result should be finite with per-variant disp"
        );
        assert!(result > 0.0, "Negative log-likelihood should be positive");
    }

    #[test]
    fn test_optimize_prob_unphased_dp_asymmetric_prob() {
        // Test with asymmetric probability (imbalance)
        let disp = vec![0.1];
        let phase_ref = vec![15, 18]; // More ref alleles
        let phase_n = vec![20, 25];
        let result_balanced =
            optimize_prob_unphased_dp(0.5, &disp, 10, 20, &phase_ref, &phase_n).unwrap();
        let result_imbalanced =
            optimize_prob_unphased_dp(0.7, &disp, 14, 20, &phase_ref, &phase_n).unwrap();
        // Both should be finite
        assert!(result_balanced.is_finite());
        assert!(result_imbalanced.is_finite());
    }

    fn vc_peak(pos: u32, rc: u32, ac: u32, gt: Option<u8>) -> VariantCounts {
        VariantCounts {
            chrom: "chr1".to_string(),
            pos,
            ref_allele: None,
            alt_allele: None,
            ref_count: rc,
            alt_count: ac,
            region: "peak1".to_string(),
            gt,
            raw_gt: gt.map(|g| if g == 0 { "0|1" } else { "1|0" }.to_string()),
        }
    }

    #[test]
    fn test_prepare_analysis_rejects_overflow_without_wrapping() {
        for (reference, alternate, pseudocount, minimum) in [
            (u32::MAX, 0, 1, 0),
            (u32::MAX, 1, 0, 0),
            (1, 1, u32::MAX, 0),
            (1, 1, 1, u32::MAX),
        ] {
            let config = AnalysisConfig {
                min_count: minimum,
                pseudocount,
                ..AnalysisConfig::default()
            };
            let error = prepare_analysis(vec![vc_peak(1, reference, alternate, None)], &config)
                .err()
                .unwrap();
            assert!(error.to_string().contains("UInt32"), "{error}");
        }
        let config = AnalysisConfig {
            min_count: 0,
            pseudocount: 0,
            ..AnalysisConfig::default()
        };
        let prepared = prepare_analysis(vec![vc_peak(1, u32::MAX - 1, 1, None)], &config).unwrap();
        assert_eq!(checked_depth(&prepared.variants[0]).unwrap(), u32::MAX);
    }

    #[test]
    fn test_region_depth_overflow_is_rejected_before_inference() {
        let error = test_fixed_dispersion(
            vec![
                vc_peak(1, u32::MAX / 2, 0, None),
                vc_peak(2, u32::MAX / 2, 2, None),
            ],
            false,
            DispersionParameters::Single { rho: 0.1 },
            false,
            0,
            NumericPolicy::Wide,
        )
        .unwrap_err();
        assert!(error.to_string().contains("region peak1"), "{error}");
        assert_eq!(
            checked_region_sum([u32::MAX - 1, 1].into_iter(), "peak1").unwrap(),
            u32::MAX
        );
    }

    fn assert_result_close(a: &ImbalanceResult, b: &ImbalanceResult) {
        assert_eq!(a.region, b.region);
        assert_eq!(a.ref_count, b.ref_count);
        assert_eq!(a.alt_count, b.alt_count);
        assert_eq!(a.n, b.n);
        assert!((a.null_ll - b.null_ll).abs() < 1e-10);
        assert!((a.alt_ll - b.alt_ll).abs() < 1e-10);
        assert!((a.mu - b.mu).abs() < 1e-10);
        assert!((a.lrt - b.lrt).abs() < 1e-10);
        assert!((a.pval - b.pval).abs() < 1e-10);
    }

    #[test]
    fn test_explicit_phasing_accepts_either_orientation_after_depth_filtering() {
        let config = AnalysisConfig {
            min_count: 10,
            pseudocount: 0,
            method: AnalysisMethod::Single,
            phased: true,
            numeric_policy: NumericPolicy::Wide,
        };
        for gt in [0, 1] {
            let variants = vec![
                vc_peak(100, 18, 4, Some(gt)),
                vc_peak(200, 12, 8, Some(gt)),
                vc_peak(300, 1, 2, None),
            ];
            let result = analyze_imbalance_detailed(variants, &config).unwrap();
            assert!(result.effective_phased);
            assert_eq!(result.results[0].snp_count, 2);
        }
    }

    #[test]
    fn test_explicit_phasing_rejects_missing_gt_in_standard_and_offset_analysis() {
        let config = AnalysisConfig {
            min_count: 10,
            pseudocount: 0,
            method: AnalysisMethod::Single,
            phased: true,
            numeric_policy: NumericPolicy::Wide,
        };
        for gt in [None, Some(0)] {
            let variants = vec![vc_peak(100, 18, 4, gt), vc_peak(200, 12, 8, None)];
            assert!(analyze_imbalance(variants.clone(), &config).is_err());
            assert!(analyze_imbalance_with_offset(variants, vec![(1.0, 0.0); 2], &config).is_err());
        }
    }

    #[test]
    fn test_single_model_missing_gt_uses_unphased_multi_snp_path() {
        let variants = vec![vc_peak(100, 18, 4, None), vc_peak(200, 5, 15, None)];
        let phased = single_model(variants.clone(), true).unwrap();
        let unphased = single_model(variants, false).unwrap();
        assert_eq!(phased.len(), 1);
        assert_eq!(unphased.len(), 1);
        assert_result_close(&phased[0], &unphased[0]);
    }

    #[test]
    fn test_multi_snp_output_removes_every_pseudocount() {
        let variants = vec![vc_peak(100, 10, 5, None), vc_peak(200, 7, 8, None)];
        let config = AnalysisConfig {
            min_count: 0,
            pseudocount: 1,
            method: AnalysisMethod::Single,
            phased: false,
            numeric_policy: NumericPolicy::Wide,
        };
        let output = analyze_imbalance_detailed(variants, &config).unwrap();
        assert_eq!(output.results.len(), 1);
        let result = &output.results[0];
        assert_eq!(result.snp_count, 2);
        assert_eq!(result.ref_count, 17);
        assert_eq!(result.alt_count, 13);
        assert_eq!(result.n, 30);
    }

    #[test]
    fn test_fixed_nuisance_keeps_archived_chi_square_pvalues() {
        let config = AnalysisConfig {
            min_count: 0,
            pseudocount: 1,
            method: AnalysisMethod::Single,
            phased: false,
            numeric_policy: NumericPolicy::Wide,
        };
        let nuisance = DispersionParameters::Single { rho: 0.04 };
        let output = analyze_imbalance_with_fixed_dispersion(
            vec![vc_peak(100, 8, 2, None)],
            &config,
            nuisance,
            false,
        )
        .unwrap();
        let result = &output.results[0];
        let expected = ChiSquared::new(1.0).unwrap().sf(result.lrt);
        assert!((result.pval - expected).abs() < 1e-12);
        assert_eq!(result.ref_count, 8);
        assert_eq!(result.alt_count, 2);
        assert!(analyze_imbalance_with_fixed_dispersion(
            vec![vc_peak(100, 8, 2, None)],
            &config,
            nuisance,
            true
        )
        .is_err());
    }

    #[test]
    fn test_fixed_linear_nuisance_is_reported_without_refitting() {
        let config = AnalysisConfig {
            min_count: 0,
            pseudocount: 0,
            method: AnalysisMethod::Linear,
            phased: false,
            numeric_policy: NumericPolicy::Wide,
        };
        let nuisance = DispersionParameters::Linear {
            d1: -4.25,
            d2: 0.031,
            depth_center: 10.0,
            depth_scale: 2.0,
        };
        let output = analyze_imbalance_with_fixed_dispersion(
            vec![vc_peak(100, 7, 5, None)],
            &config,
            nuisance,
            false,
        )
        .unwrap();
        assert_eq!(output.linear_params, Some((-4.25, 0.031)));
        assert_eq!(output.linear_depth_center, Some(10.0));
        assert_eq!(output.linear_depth_scale, Some(2.0));
        assert_eq!(output.rho, None);
        assert_eq!(output.n_observations, 1);
    }

    #[test]
    fn test_fixed_linear_nuisance_rejects_invalid_scale() {
        let config = AnalysisConfig {
            min_count: 0,
            pseudocount: 0,
            method: AnalysisMethod::Linear,
            phased: false,
            numeric_policy: NumericPolicy::Wide,
        };
        for depth_scale in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            let error = analyze_imbalance_with_fixed_dispersion(
                vec![vc_peak(100, 7, 5, None)],
                &config,
                DispersionParameters::Linear {
                    d1: -4.0,
                    d2: 0.1,
                    depth_center: 12.0,
                    depth_scale,
                },
                false,
            )
            .unwrap_err();
            assert!(error.to_string().contains("finite and positive"));
        }
    }

    #[test]
    fn test_linear_fit_preserves_adjusted_depth_predictor() {
        let variants = vec![
            vc_peak(100, 8, 2, None),
            vc_peak(200, 10, 10, None),
            vc_peak(300, 18, 12, None),
        ];
        let config = AnalysisConfig {
            min_count: 0,
            pseudocount: 3,
            method: AnalysisMethod::Linear,
            phased: false,
            numeric_policy: NumericPolicy::Wide,
        };
        let fit = fit_imbalance_dispersion(variants, &config).unwrap();
        let (center, scale) = fit.parameters.linear_depth_standardization().unwrap();
        assert_eq!((center, scale), (-6.0, 1.0));
        let (intercept, slope) = fit.parameters.linear_params().unwrap();
        for depth in [10, 20, 30] {
            assert_eq!(
                fit.parameters.rho_at_depth(depth),
                clamp_rho(expit(intercept + (depth + 6) as f64 * slope))
            );
        }
    }

    #[test]
    fn test_linear_fit_accepts_constant_raw_depth() {
        let variants = vec![vc_peak(100, 8, 2, None), vc_peak(200, 6, 4, None)];
        let config = AnalysisConfig {
            min_count: 0,
            pseudocount: 2,
            method: AnalysisMethod::Linear,
            phased: false,
            numeric_policy: NumericPolicy::Wide,
        };
        let fit = fit_imbalance_dispersion(variants, &config).unwrap();
        assert_eq!(
            fit.parameters.linear_depth_standardization(),
            Some((-4.0, 1.0))
        );
        assert!(fit.parameters.rho_at_depth(10).is_finite());
    }

    #[test]
    fn offset_betabinom_orientation_null_pseudocounts_pochhammer_and_dedupe_oracle() {
        // 1a) Exact Binomial limit (`rho = 1e-8`): exact `theta_alt = 0.50` (`< 2e-5`) across `pc in [0, 1, 5, 20]`:
        for pc in [0.0, 1.0, 5.0, 20.0] {
            let (p_plug, p_marg, p_sup, th_alt) =
                evaluate_offset_betabinom_single(44, 55, 1.25, 0.03, 1e-8, pc).unwrap();
            assert!(
                (th_alt - 0.50).abs() < 2e-5,
                "Expected exact Binomial-limit null theta_alt=0.50 at pc={pc}, got {th_alt}"
            );
            assert!(p_plug > 0.999 && p_marg > 0.99 && p_sup > 0.99);
        }
        // 1b) Overdispersed Beta-Binomial (`rho = 0.02`): finite-sample digamma curvature keeps `|theta_alt - 0.50| < 2e-3`
        // and `pval > 0.98` across all null-aligned continuous pseudocounts `pc in [0, 1, 5, 20]`:
        for pc in [0.0, 1.0, 5.0, 20.0] {
            let (p_plug, p_marg, p_sup, th_alt) =
                evaluate_offset_betabinom_single(44, 55, 1.25, 0.03, 0.02, pc).unwrap();
            assert!(
                (th_alt - 0.50).abs() < 2e-3,
                "Expected overdispersed null theta_alt within 2e-3 of 0.50 at pc={pc}, got {th_alt}"
            );
            assert!(
                p_plug > 0.98 && p_marg > 0.98 && p_sup > 0.98,
                "Expected null pvals > 0.98 at pc={pc}, got ({p_plug}, {p_marg}, {p_sup})"
            );
        }

        // 2) Ordering & conservativeness under strong signal (`20 REF : 80 ALT` under `eta = 1.15, se = 0.05`):
        let (p_plug, p_marg, p_sup, th_sig) =
            evaluate_offset_betabinom_single(20, 80, 1.15, 0.05, 0.02, 1.0).unwrap();
        assert!(th_sig > 0.70);
        assert!(
            p_plug <= p_marg + 1e-9 && p_marg <= p_sup + 1e-9,
            "Expected p_plug ({p_plug}) <= p_marg ({p_marg}) <= p_sup ({p_sup})"
        );

        // 3) Pochhammer `ln_1p` stability at extreme `M = alpha + beta > 10^8` (`rho = 1e-9`):
        let lp_extreme = betabinom_logpmf_cont(45.0, 100.0, 0.45 * 1.0e9, 0.55 * 1.0e9).unwrap();
        assert!(
            lp_extreme.is_finite() && lp_extreme > -3.0 && lp_extreme < -2.0,
            "lp={lp_extreme}"
        );

        // 3b) `[MEDIUM-4]` Regularized Berger-Boos interior `LRT == 0` under large `pseudocount = 5.0`:
        // `(ref=2, alt=18, eta=1.0, se=0.4089)` has `emp_log_odds = ln(9) = 2.197 > hi_d = 2.0`,
        // while regularized `ln(23/7) = 1.190` lies strictly inside `[-2.0, 2.0]` -> `pval_sup` MUST be `1.0`!
        let (_pp_m4, _pm_m4, ps_m4, _) =
            evaluate_offset_betabinom_single(2, 18, 1.0, 0.4089, 1.0e-8, 5.0).unwrap();
        assert!(
            ps_m4 > 0.9999,
            "Expected interior regularized LRT=0 -> pval_sup=1.0, got {ps_m4}"
        );

        // 3c) `[CRITICAL-2B]` Multi-variant opposite-sign calibration error (`z_0 = +2.5, z_1 = -2.5`):
        // Insertion (`0|1`, `35:65`) + Deletion (`0|1`, `65:35`) in cis with `se = 0.25` each MUST yield `pval_sup == 1.0`!
        let v_ins_opp = VariantCounts {
            chrom: "chr1".into(),
            pos: 100,
            ref_allele: Some("A".into()),
            alt_allele: Some("ACGTACGTAC".into()),
            ref_count: 35,
            alt_count: 65,
            region: "peak_opp".into(),
            gt: Some(0),
            raw_gt: Some("0|1".into()),
        };
        let v_del_opp = VariantCounts {
            chrom: "chr1".into(),
            pos: 200,
            ref_allele: Some("TGCATGCATG".into()),
            alt_allele: Some("T".into()),
            ref_count: 65,
            alt_count: 35,
            region: "peak_opp".into(),
            gt: Some(0),
            raw_gt: Some("0|1".into()),
        };
        let res_opp = analyze_imbalance_with_offset(
            vec![v_ins_opp, v_del_opp],
            vec![(1.0, 0.25), (1.0, 0.25)],
            &AnalysisConfig {
                min_count: 1,
                pseudocount: 0,
                method: AnalysisMethod::Single,
                phased: true,
                numeric_policy: NumericPolicy::Wide,
            },
        )
        .unwrap();
        assert!(
            res_opp[0].pval_sup > 0.9999,
            "Expected opposite-sign multi-variant Berger-Boos pval_sup == 1.0, got {}",
            res_opp[0].pval_sup
        );

        // 4) Co-localized SNV + indel at identical `(chr1, 500)` retained by `DedupeKey` + unphased split domain:
        let v_snv = VariantCounts {
            chrom: "chr1".into(),
            pos: 500,
            ref_allele: Some("A".into()),
            alt_allele: Some("G".into()),
            ref_count: 50,
            alt_count: 50,
            region: "peak_coloc".into(),
            gt: Some(0),
            raw_gt: Some("0|1".into()),
        };
        let v_ind = VariantCounts {
            chrom: "chr1".into(),
            pos: 500,
            ref_allele: Some("A".into()),
            alt_allele: Some("ACGTACGTAC".into()),
            ref_count: 44,
            alt_count: 55,
            region: "peak_coloc".into(),
            gt: Some(0),
            raw_gt: Some("0|1".into()),
        };
        let cfg_ph = AnalysisConfig {
            min_count: 1,
            pseudocount: 1,
            method: AnalysisMethod::Single,
            phased: true,
            numeric_policy: NumericPolicy::Wide,
        };
        let res_ph = analyze_imbalance_with_offset(
            vec![v_snv.clone(), v_ind.clone()],
            vec![(1.0, 0.0), (1.25, 0.02)],
            &cfg_ph,
        )
        .unwrap();
        assert_eq!(res_ph.len(), 1);
        assert_eq!(res_ph[0].base.snp_count, 2);
        assert!(res_ph[0].base.pval > 0.99);

        let cfg_unph = AnalysisConfig {
            phased: false,
            ..cfg_ph
        };
        let res_unph = analyze_imbalance_with_offset(
            vec![v_snv, v_ind],
            vec![(1.0, 0.0), (1.25, 0.02)],
            &cfg_unph,
        )
        .unwrap();
        assert_eq!(res_unph[0].base.snp_count, 2);
        assert!(res_unph[0].base.pval > 0.99);
    }

    #[test]
    fn test_auto_numeric_policy_prefers_centered_and_falls_back_cleanly() {
        // Default single model with positive adjusted counts and N <= 65535 uses Centered.
        let normal = analyze_imbalance_detailed(
            vec![vc_peak(100, 20, 20, None)],
            &AnalysisConfig::default(),
        )
        .unwrap();
        assert_eq!(normal.numeric_policy, NumericPolicy::Centered);
        assert_eq!(normal.results[0].pval, 1.0);

        // Linear model auto-falls back to Wide.
        let linear = analyze_imbalance_detailed(
            vec![vc_peak(100, 12, 8, None), vc_peak(200, 18, 22, None)],
            &AnalysisConfig {
                method: AnalysisMethod::Linear,
                ..AnalysisConfig::default()
            },
        )
        .unwrap();
        assert_eq!(linear.numeric_policy, NumericPolicy::Wide);

        // Single-SNP adjusted depth > 65535 auto-falls back to Wide.
        let high_depth = analyze_imbalance_detailed(
            vec![vc_peak(100, 40000, 40000, None)],
            &AnalysisConfig::default(),
        )
        .unwrap();
        assert_eq!(high_depth.numeric_policy, NumericPolicy::Wide);

        // Multi-SNP region sum > 65535 (each SNP <= 65535) auto-falls back to Wide.
        let high_region = analyze_imbalance_detailed(
            vec![
                vc_peak(100, 20000, 20000, None),
                vc_peak(200, 20000, 20000, None),
            ],
            &AnalysisConfig::default(),
        )
        .unwrap();
        assert_eq!(high_region.numeric_policy, NumericPolicy::Wide);

        // Zero adjusted count (pseudocount = 0) auto-falls back to Wide.
        let zero_count = analyze_imbalance_detailed(
            vec![vc_peak(100, 20, 0, None)],
            &AnalysisConfig {
                pseudocount: 0,
                ..AnalysisConfig::default()
            },
        )
        .unwrap();
        assert_eq!(zero_count.numeric_policy, NumericPolicy::Wide);

        // Explicit Centered fails closed on Linear, zero count, and N > 65535.
        assert!(analyze_imbalance_detailed(
            vec![vc_peak(100, 12, 8, None), vc_peak(200, 18, 22, None)],
            &AnalysisConfig {
                method: AnalysisMethod::Linear,
                numeric_policy: NumericPolicy::Centered,
                ..AnalysisConfig::default()
            },
        )
        .is_err());
        assert!(analyze_imbalance_detailed(
            vec![vc_peak(100, 20, 0, None)],
            &AnalysisConfig {
                pseudocount: 0,
                numeric_policy: NumericPolicy::Centered,
                ..AnalysisConfig::default()
            },
        )
        .is_err());
        assert!(analyze_imbalance_detailed(
            vec![vc_peak(100, 40000, 40000, None)],
            &AnalysisConfig {
                numeric_policy: NumericPolicy::Centered,
                ..AnalysisConfig::default()
            },
        )
        .is_err());
    }
}
