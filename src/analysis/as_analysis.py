"""
Author: Aaron Ho
Python Version: 3.9
"""

# Default Python package Imports
import inspect
import math
import time
import timeit
from collections.abc import Callable
from pathlib import Path
from typing import Any, Literal, cast

import numpy as np

# External package imports
import pandas as pd
from numpy.typing import NDArray
from scipy.optimize import OptimizeResult, minimize, minimize_scalar
from scipy.special import expit
from scipy.stats import betabinom, chi2, false_discovery_control

from wasp2.cli import create_spinner_progress, error, info, success

try:
    from wasp2_rust import compat_betaln as _compat_betaln
    from wasp2_rust import stable_betabinom as _stable_betabinom
except ImportError:
    _compat_betaln = None
    _stable_betabinom = None

# =============================================================================
# BETA-BINOMIAL RHO PARAMETER BOUNDS (Issue #228)
# =============================================================================
# The beta-binomial parameterization uses alpha = mu * (1-rho) / rho, which
# causes division by zero when rho=0 and produces zero alpha/beta when rho=1.
# We clamp rho to (epsilon, 1-epsilon) to prevent numerical instability.
# =============================================================================

RHO_EPSILON: float = 1e-10
_RHO_MAX: float = 1.0 - RHO_EPSILON
_LOG_F32_LUT: NDArray[np.float32] = np.log(np.arange(1, 65536, dtype=np.float32))
_SCALAR_FLOAT_TYPES = (float, int, np.floating, np.integer)


def clamp_rho(rho: float | NDArray[np.float64]) -> float | NDArray[np.float64]:
    """
    Clamp dispersion parameter rho to safe range (epsilon, 1-epsilon).

    The beta-binomial parameterization uses alpha = mu * (1-rho) / rho, which
    causes division by zero when rho=0 and produces zero alpha/beta when rho=1.
    This function prevents these boundary issues.

    Args:
        rho: Dispersion parameter (scalar or array), expected in [0, 1]

    Returns:
        Clamped rho in range (RHO_EPSILON, 1 - RHO_EPSILON)
    """
    if isinstance(rho, _SCALAR_FLOAT_TYPES):
        val = float(rho)
        if val < RHO_EPSILON:
            return RHO_EPSILON
        if val > _RHO_MAX:
            return _RHO_MAX
        return val
    return np.clip(rho, RHO_EPSILON, _RHO_MAX)


def prepare_inference_counts(
    ref_counts: NDArray[np.integer[Any]],
    alt_counts: NDArray[np.integer[Any]],
    pseudocount: int = 0,
) -> tuple[NDArray[np.unsignedinteger[Any]], NDArray[np.unsignedinteger[Any]]]:
    """Use archived SciPy count precision only when every intermediate fits.

    Accumulation remains wide. The original UInt16 inputs select a different
    SciPy arithmetic path, which is retained for its valid numerical domain.
    Larger counts use UInt64 without reproducing the archive's overflow.
    """
    if not isinstance(pseudocount, (int, np.integer)) or pseudocount < 0:
        raise ValueError("Pseudocount must be a nonnegative integer")
    pseudocount = int(pseudocount)
    ref = np.asarray(ref_counts)
    alt = np.asarray(alt_counts)
    if ref.shape != alt.shape or ref.dtype.kind not in "ui" or alt.dtype.kind not in "ui":
        raise ValueError("Reference and alternate counts must be matching integer arrays")
    if np.any(ref < 0) or np.any(alt < 0):
        raise ValueError("Allele counts must be nonnegative")
    ref = ref.astype(np.uint64, copy=False)
    alt = alt.astype(np.uint64, copy=False)
    maximum = int(np.iinfo(np.uint64).max)
    if (
        pseudocount > maximum
        or np.any(ref > maximum - pseudocount)
        or np.any(alt > maximum - pseudocount)
    ):
        raise OverflowError("Pseudocount exceeds UInt64 count capacity")
    ref = ref + np.uint64(pseudocount)
    alt = alt + np.uint64(pseudocount)
    if np.any(ref > np.uint64(maximum) - alt):
        raise OverflowError("Total allele count exceeds UInt64 capacity")
    total = ref + alt
    if np.any(total == maximum):
        raise OverflowError("N + 1 exceeds UInt64 count capacity")
    # SciPy's beta-binomial arithmetic also evaluates N + 1.
    if np.all(total < np.iinfo(np.uint16).max):
        return ref.astype(np.uint16), total.astype(np.uint16)
    return ref, total


def beta_binomial_logpmf(k: Any, n: Any, alpha: Any, beta: Any) -> Any:
    """Preserve the finite archived CSV/SC numerical input contract.

    NumPy 2 changes UInt16 minus the zero-dimensional default location to Int64
    in scipy.stats.logpmf. Explicit intermediate dtypes preserve NumPy 1.26.4 /
    SciPy 1.13.1 arithmetic without tying production inference to installed
    SciPy argument-promotion rules. Wide count inputs retain SciPy's wide path.
    """
    # Fast path 1: scalar uint16 counts with scalar float shapes (e.g., opt_prob / single-SNP).
    if (
        _compat_betaln is not None
        and type(k) is np.uint16
        and type(n) is np.uint16
        and isinstance(alpha, _SCALAR_FLOAT_TYPES)
        and isinstance(beta, _SCALAR_FLOAT_TYPES)
    ):
        ri = int(k)
        di = int(n)
        a = float(alpha)
        b = float(beta)
        if (
            di < 65535
            and ri <= di
            and a > 0.0
            and b > 0.0
            and math.isfinite(a)
            and math.isfinite(b)
            and (a + b) < 65536.0
        ):
            c_beta, n_beta, d_beta = _compat_betaln(
                [float(di - ri + 1), float(ri) + a, a],
                [float(ri + 1), float(di - ri) + b, b],
            )
            return np.float64((-float(_LOG_F32_LUT[di]) - c_beta) + n_beta - d_beta)

    # Fast path 2: 1D uint16 count arrays with scalar float shapes (e.g., opt_unphased_dp / null_ll).
    if (
        _compat_betaln is not None
        and type(k) is np.ndarray
        and type(n) is np.ndarray
        and k.ndim == 1
        and n.ndim == 1
        and k.dtype == np.uint16
        and n.dtype == np.uint16
        and k.shape == n.shape
        and k.size > 0
        and isinstance(alpha, _SCALAR_FLOAT_TYPES)
        and isinstance(beta, _SCALAR_FLOAT_TYPES)
    ):
        a = float(alpha)
        b = float(beta)
        if a > 0.0 and b > 0.0 and math.isfinite(a) and math.isfinite(b) and (a + b) < 65536.0:
            m = k.size
            if m == 1:
                r0 = int(k[0])
                d0 = int(n[0])
                if d0 < 65535 and r0 <= d0:
                    c_beta, n_beta, d_beta = _compat_betaln(
                        [float(d0 - r0 + 1), float(r0) + a, a],
                        [float(r0 + 1), float(d0 - r0) + b, b],
                    )
                    comb = float(np.float32(-_LOG_F32_LUT[d0] - np.float32(c_beta)))
                    return np.array([comb + n_beta - d_beta], dtype=np.float64)
            elif int(n.max()) < 65535 and bool((k <= n).all()):
                if m <= 16:
                    r_list = k.tolist()
                    d_list = n.tolist()
                    left = [float(d - r + 1) for r, d in zip(r_list, d_list)]
                    left.extend(float(r) + a for r in r_list)
                    left.extend([a] * m)
                    right = [float(r + 1) for r in r_list]
                    right.extend(float(d - r) + b for r, d in zip(r_list, d_list))
                    right.extend([b] * m)
                    values = np.asarray(_compat_betaln(left, right), dtype=np.float64)
                    c_beta_a = values[:m]
                    n_beta_a = values[m : 2 * m]
                    d_beta_a = values[2 * m :]
                else:
                    wide_ref = k.astype(np.float64)
                    wide_depth = n.astype(np.float64)
                    wide_diff = wide_depth - wide_ref
                    left_arr = np.empty(3 * m, dtype=np.float64)
                    left_arr[:m] = wide_diff + 1.0
                    left_arr[m : 2 * m] = wide_ref + a
                    left_arr[2 * m :] = a
                    right_arr = np.empty(3 * m, dtype=np.float64)
                    right_arr[:m] = wide_ref + 1.0
                    right_arr[m : 2 * m] = wide_diff + b
                    right_arr[2 * m :] = b
                    values = np.asarray(
                        _compat_betaln(left_arr.tolist(), right_arr.tolist()), dtype=np.float64
                    )
                    c_beta_a = values[:m]
                    n_beta_a = values[m : 2 * m]
                    d_beta_a = values[2 * m :]
                combinatorial = (-_LOG_F32_LUT[n] - c_beta_a.astype(np.float32)).astype(np.float64)
                return combinatorial + n_beta_a - d_beta_a

    ref, depth = np.asarray(k), np.asarray(n)
    shape_a, shape_b = np.asarray(alpha, dtype=np.float64), np.asarray(beta, dtype=np.float64)
    # Match the Rust stability boundary. Preserve the archived count precision
    # for other rows even when a batch contains extreme shape parameters.
    with np.errstate(over="ignore"):
        large = (shape_a + shape_b >= 65536.0) | (depth >= 65535)
    if np.any(large):
        stable_fn = _stable_betabinom
        if stable_fn is None:
            from wasp2_rust import stable_betabinom as stable_fn

        r, d, a_arr, b_arr, large = np.broadcast_arrays(ref, depth, shape_a, shape_b, large)
        use = (
            large
            & (a_arr > 0)
            & (b_arr > 0)
            & np.isfinite(a_arr)
            & np.isfinite(b_arr)
            & (r >= 0)
            & (r <= d)
        )
        if np.any(use):
            out = np.empty(r.shape, dtype=np.float64)
            out[use] = stable_fn(*(x[use].tolist() for x in (r, d, a_arr, b_arr)))
            if not np.all(use):
                out[~use] = _ordinary_logpmf(
                    r[~use], d[~use], a_arr[~use], b_arr[~use], ref.ndim == 0
                )
            return out[()]
    return _ordinary_logpmf(ref, depth, shape_a, shape_b, ref.ndim == 0)


def _ordinary_logpmf(ref: Any, depth: Any, shape_a: Any, shape_b: Any, scalar: bool) -> Any:
    if not (
        ref.dtype == np.uint16
        and depth.dtype == np.uint16
        and np.all(depth < 65535)
        and np.all(ref <= depth)
        and np.all(np.isfinite(shape_a) & (shape_a > 0))
        and np.all(np.isfinite(shape_b) & (shape_b > 0))
    ):
        return betabinom.logpmf(ref, depth, shape_a, shape_b)
    betaln_fn = _compat_betaln
    if betaln_fn is None:
        from wasp2_rust import compat_betaln as betaln_fn

    if not (ref.shape == depth.shape == shape_a.shape == shape_b.shape):
        ref, depth, shape_a, shape_b = np.broadcast_arrays(ref, depth, shape_a, shape_b)
    wide_ref, wide_depth = ref.astype(np.float64), depth.astype(np.float64)
    wide_diff = wide_depth - wide_ref
    left = np.concatenate(
        [
            (wide_diff + 1).reshape(-1),
            (wide_ref + shape_a).reshape(-1),
            shape_a.reshape(-1),
        ]
    )
    right = np.concatenate(
        [
            (wide_ref + 1).reshape(-1),
            (wide_diff + shape_b).reshape(-1),
            shape_b.reshape(-1),
        ]
    )
    values = np.asarray(betaln_fn(left.tolist(), right.tolist()), dtype=np.float64)
    combinatorial_beta, numerator_beta, denominator_beta = values.reshape((3, *ref.shape))
    log_depth = _LOG_F32_LUT[depth]
    if scalar:
        combinatorial = -log_depth.astype(np.float64) - combinatorial_beta
    else:
        combinatorial = (-log_depth - combinatorial_beta.astype(np.float32)).astype(np.float64)
    return combinatorial + numerator_beta - denominator_beta


def opt_linear(
    disp_params: NDArray[np.float64],
    ref_counts: NDArray[np.integer[Any]],
    n_array: NDArray[np.integer[Any]],
) -> float:
    """
    Optimize dispersion parameter weighted by N
    (Function called by optimizer)

    :param disp_params: Array of dispersion parameters [disp1, disp2]
    :param ref_counts: Array of reference allele counts
    :param n_array: Array of total counts (N)
    :return: Negative log-likelihood value
    """
    disp1, disp2 = disp_params

    exp_in = disp1 + (n_array * disp2)
    exp_in = np.select([exp_in > 10, exp_in < -10], [10, -10], default=exp_in)

    rho = clamp_rho(expit(exp_in))

    ll = -np.sum(
        beta_binomial_logpmf(ref_counts, n_array, (0.5 * (1 - rho) / rho), (0.5 * (1 - rho) / rho))
    )  # If alpha is beta

    return float(ll)


def opt_prob(
    in_prob: float | NDArray[np.float64],
    in_rho: float | NDArray[np.float64],
    k: int | NDArray[np.integer[Any]],
    n: int | NDArray[np.integer[Any]],
    log: bool = True,
) -> float | NDArray[np.float64]:
    """
    Optimize Probability value that maximizes imbalance likelihood.
    (Function called by optimizer)

    **CRITICAL FUNCTION** - Used by as_analysis_sc.py and compare_ai.py

    :param in_prob: Probability parameter (scalar or array)
    :param in_rho: Dispersion parameter (scalar or array)
    :param k: Reference allele count(s)
    :param n: Total count(s)
    :param log: If True, return negative log-likelihood; if False, return pmf
    :return: Negative log-likelihood (if log=True) or probability mass (if log=False)
    """
    prob = in_prob
    rho = clamp_rho(in_rho)  # Prevent division by zero at boundaries

    alpha = prob * (1 - rho) / rho
    beta = (1 - prob) * (1 - rho) / rho

    if log is True:
        ll = -1 * beta_binomial_logpmf(k, n, alpha, beta)
    else:
        ll = np.exp(beta_binomial_logpmf(k, n, alpha, beta))

    return cast(float | NDArray[np.float64], ll)


# updated phasing optimizer: currently used in single-cell analysis
# This version modifies prob arr outside of func
# GT phase should be with respect to first snp on first chrom
def opt_phased_new(
    prob: float,
    disp: float | NDArray[np.float64],
    ref_data: NDArray[np.integer[Any]],
    n_data: NDArray[np.integer[Any]],
    gt_data: NDArray[np.integer[Any]],
) -> float:
    """
    Optimize likelihood for phased data (updated version for single-cell analysis).

    **CRITICAL FUNCTION** - Used by as_analysis_sc.py and compare_ai.py

    :param prob: Probability parameter to optimize
    :param disp: Dispersion parameter (scalar or array)
    :param ref_data: Array of reference allele counts
    :param n_data: Array of total counts
    :param gt_data: Array of genotype phase information
    :return: Negative log-likelihood value
    """
    # phase and prob with respect to snp1 as ref
    phased_ll = opt_prob(np.abs(prob - gt_data), disp, ref_data, n_data)

    return float(np.sum(phased_ll))


# Updated unphasing optimizer using DP
def opt_unphased_dp(
    prob: float,
    disp: float | NDArray[np.float64],
    first_ref: NDArray[np.integer[Any]],
    first_n: NDArray[np.integer[Any]],
    phase_ref: NDArray[np.integer[Any]],
    phase_n: NDArray[np.integer[Any]],
) -> float:
    """
    Optimize likelihood while taking phase into account using dynamic programming.

    **CRITICAL FUNCTION** - Used by as_analysis_sc.py and compare_ai.py

    :param prob: Probability parameter to optimize
    :param disp: Dispersion parameter (scalar or array)
    :param first_ref: Reference count for first position (length 1 array)
    :param first_n: Total count for first position (length 1 array)
    :param phase_ref: Array of reference counts for subsequent positions
    :param phase_n: Array of total counts for subsequent positions
    :return: Negative log-likelihood value
    """
    # Split per-variant dispersion for first vs subsequent positions (linear model)
    if isinstance(disp, np.ndarray) and disp.ndim > 0 and len(disp) > 1:
        first_disp = disp[0]
        phase_disp = disp[1:]
    else:
        first_disp = disp
        phase_disp = disp

    # Get likelihood of first pos
    first_ll = opt_prob(prob, first_disp, first_ref[0], first_n[0])

    # Preserve the archived sequential arithmetic while products remain normal.
    # Equivalent log-space operations can select another symmetric optimum.
    forward = np.atleast_1d(opt_prob(prob, phase_disp, phase_ref, phase_n, log=False))
    reverse = np.atleast_1d(opt_prob(1 - prob, phase_disp, phase_ref, phase_n, log=False))
    previous = 1.0
    for p1, p2 in zip(forward, reverse, strict=True):
        phase1, phase2 = previous * p1, previous * p2
        previous = 0.5 * phase1 + 0.5 * phase2
        if previous < np.finfo(float).tiny:
            break
    else:
        return float(first_ll - np.log(previous))

    # Get LOG likelihood with regard to phasing of first pos.
    # opt_prob(..., log=True) returns the NEGATIVE log-pmf, so negate to get the
    # log-pmf itself for stable log-space accumulation.
    lp1 = -opt_prob(prob, phase_disp, phase_ref, phase_n, log=True)
    lp2 = -opt_prob(1 - prob, phase_disp, phase_ref, phase_n, log=True)

    # Accumulate in LOG-space (mathematically identical to the old linear product,
    # but without underflow). For each position:
    #   log(0.5 * p1 + 0.5 * p2) = log(0.5) + logaddexp(log(p1), log(p2))
    # np.logaddexp is the 2-arg logsumexp computed stably.
    log_prev: float = 0.0
    # lp1 and lp2 are arrays when phase_ref/phase_n are arrays
    lp1_arr = cast(NDArray[np.float64], lp1)
    lp2_arr = cast(NDArray[np.float64], lp2)
    for lp1_i, lp2_i in zip(lp1_arr, lp2_arr):
        log_prev += np.log(0.5) + np.logaddexp(lp1_i, lp2_i)

    return float(first_ll + (-log_prev))


def parse_opt(
    df: pd.DataFrame, disp: float | NDArray[np.float64] | None = None, phased: bool = False
) -> tuple[float, float]:
    """
    Optimize necessary data when running model

    :param df: Dataframe with allele counts
    :param disp: pre-computed dispersion parameter, defaults to None
    :param phased: Whether data is phased
    :return: Tuple of (alt_ll, mu) - likelihood of alternate model and imbalance proportion
    """
    snp_count = df.shape[0]

    # Create array used for AI analysis
    ref_array = df["ref_count"].to_numpy()
    n_array = df["N"].to_numpy()

    # In the case that we do use linear model with disp per N
    if disp is None:
        disp = df["disp"].to_numpy()

    res: OptimizeResult
    if snp_count > 1:
        # If data is phased
        if phased:
            # Use known phasing info
            gt_array = df["GT"].to_numpy()

            # First pos with respect to ref
            if gt_array[0] > 0:
                gt_array = 1 - gt_array

            res = minimize_scalar(
                opt_phased_new,
                args=(disp, ref_array, n_array, gt_array),
                method="bounded",
                bounds=(0, 1),
            )

        else:
            # Use unphased algorithm for subsequent phases
            first_ref = ref_array[:1]
            first_n = n_array[:1]

            phase_ref = ref_array[1:]
            phase_n = n_array[1:]

            res = minimize_scalar(
                opt_unphased_dp,
                args=(disp, first_ref, first_n, phase_ref, phase_n),
                method="bounded",
                bounds=(0, 1),
            )

    else:
        # Single site optimize
        res = minimize_scalar(
            opt_prob, args=(disp, ref_array[0], n_array[0]), method="bounded", bounds=(0, 1)
        )

    # Get res data
    mu: float = float(np.asarray(res["x"]).reshape(-1)[0])
    alt_ll: float = float(np.asarray(-1 * res["fun"]).reshape(-1)[0])

    return alt_ll, mu


def _parse_opt_arrays(
    ref_array: NDArray[Any],
    n_array: NDArray[Any],
    disp: float | NDArray[np.float64],
    gt_array: NDArray[Any] | None = None,
    phased: bool = False,
) -> tuple[float, float]:
    """Array-based equivalent of `parse_opt`, avoiding per-group pandas DataFrame slicing."""
    snp_count = ref_array.shape[0]
    res: OptimizeResult
    if snp_count > 1:
        if phased:
            assert gt_array is not None
            if gt_array[0] > 0:
                gt_array = 1 - gt_array
            res = minimize_scalar(
                opt_phased_new,
                args=(disp, ref_array, n_array, gt_array),
                method="bounded",
                bounds=(0, 1),
            )
        else:
            res = minimize_scalar(
                opt_unphased_dp,
                args=(disp, ref_array[:1], n_array[:1], ref_array[1:], n_array[1:]),
                method="bounded",
                bounds=(0, 1),
            )
    else:
        res = minimize_scalar(
            opt_prob, args=(disp, ref_array[0], n_array[0]), method="bounded", bounds=(0, 1)
        )
    mu: float = float(np.asarray(res["x"]).reshape(-1)[0])
    alt_ll: float = float(np.asarray(-1 * res["fun"]).reshape(-1)[0])
    return alt_ll, mu


def _group_model_arrays(
    df: pd.DataFrame,
    region_col: str,
    null_ll_all: NDArray[np.float64],
    disp_scalar: float | None,
    disp_array: NDArray[np.float64] | None,
    phased: bool,
) -> pd.DataFrame:
    """Group-wise likelihood evaluation using contiguous NumPy slices instead of pandas groupby.apply."""
    ref_array = df["ref_count"].to_numpy()
    n_array = df["N"].to_numpy()
    gt_array = df["GT"].to_numpy() if phased else None

    reg_series = df[region_col]
    codes, uniques = pd.factorize(reg_series, sort=False)
    if len(uniques) == 0:
        return pd.DataFrame(columns=[region_col, "null_ll", "alt_ll", "mu", "lrt", "pval"])

    valid_mask = codes >= 0
    if not bool(valid_mask.all()):
        codes = codes[valid_mask]
        ref_array = ref_array[valid_mask]
        n_array = n_array[valid_mask]
        null_ll_all = null_ll_all[valid_mask]
        if gt_array is not None:
            gt_array = gt_array[valid_mask]
        if disp_array is not None:
            disp_array = disp_array[valid_mask]

    order = np.argsort(codes, kind="mergesort")
    counts = np.bincount(codes, minlength=len(uniques))
    ref_sorted = ref_array[order]
    n_sorted = n_array[order]
    null_sorted = null_ll_all[order]
    gt_sorted = gt_array[order] if gt_array is not None else None
    disp_sorted = disp_array[order] if disp_array is not None else None

    n_groups = len(uniques)
    null_lls = np.empty(n_groups, dtype=np.float64)
    alt_lls = np.empty(n_groups, dtype=np.float64)
    mus = np.empty(n_groups, dtype=np.float64)

    offset = 0
    for g_idx in range(n_groups):
        cnt = int(counts[g_idx])
        end = offset + cnt
        null_lls[g_idx] = float(np.sum(null_sorted[offset:end]))
        g_disp: float | NDArray[np.float64] = (
            disp_sorted[offset:end] if disp_sorted is not None else cast(float, disp_scalar)
        )
        g_gt = gt_sorted[offset:end] if gt_sorted is not None else None
        alt_ll_v, mu_v = _parse_opt_arrays(
            ref_sorted[offset:end], n_sorted[offset:end], g_disp, g_gt, phased=phased
        )
        alt_lls[g_idx] = alt_ll_v
        mus[g_idx] = mu_v
        offset = end

    lrt = -2.0 * (null_lls - alt_lls)
    pval = chi2.sf(lrt, 1)
    return pd.DataFrame(
        {
            region_col: uniques,
            "null_ll": null_lls,
            "alt_ll": alt_lls,
            "mu": mus,
            "lrt": lrt,
            "pval": pval,
        }
    )


def single_model(df: pd.DataFrame, region_col: str, phased: bool = False) -> pd.DataFrame:
    """
    Find allelic imbalance using normal beta-binomial model

    :param df: Dataframe with allele counts
    :param region_col: Name of column to group by
    :param phased: Whether data is phased
    :return: Dataframe with imbalance likelihood
    """
    info("Running analysis with single dispersion model")

    def opt_disp(rho: float, ref_data: NDArray[Any], n_data: NDArray[Any]) -> float:
        """Negative log-likelihood for dispersion optimization (rho clamped)."""
        rho_safe = float(clamp_rho(rho))
        return float(
            -np.sum(
                beta_binomial_logpmf(
                    ref_data,
                    n_data,
                    (0.5 * (1 - rho_safe) / rho_safe),
                    (0.5 * (1 - rho_safe) / rho_safe),
                )
            )
        )

    ref_array = df["ref_count"].to_numpy()
    n_array = df["N"].to_numpy()

    disp_start = timeit.default_timer()

    with create_spinner_progress() as progress:
        progress.add_task("Optimizing dispersion parameter", total=None)
        disp: float = float(
            clamp_rho(
                minimize_scalar(
                    opt_disp, args=(ref_array, n_array), method="bounded", bounds=(0, 1)
                )["x"]
            )
        )

    success(f"Optimized dispersion parameter ({timeit.default_timer() - disp_start:.2f}s)")

    ll_start = timeit.default_timer()

    with create_spinner_progress() as progress:
        progress.add_task("Optimizing imbalance likelihood", total=None)
        if isinstance(df[region_col].dtype, pd.CategoricalDtype):
            group_df = df.groupby(region_col, sort=False)
            include_groups_supported = (
                "include_groups" in inspect.signature(group_df.apply).parameters
            )
            apply_kwargs = {"include_groups": False} if include_groups_supported else {}
            null_test = group_df.apply(
                lambda x: np.sum(
                    beta_binomial_logpmf(
                        x["ref_count"].to_numpy(),
                        x["N"].to_numpy(),
                        (0.5 * (1 - disp) / disp),
                        (0.5 * (1 - disp) / disp),
                    )
                ),
                **apply_kwargs,
            )
            alt_test = group_df.apply(lambda x: parse_opt(x, disp, phased=phased), **apply_kwargs)
            alt_df = pd.DataFrame(alt_test.tolist(), columns=["alt_ll", "mu"], index=alt_test.index)
            ll_df = pd.concat([null_test, alt_df], axis=1).reset_index()
            ll_df.columns = [region_col, "null_ll", "alt_ll", "mu"]
            ll_df["lrt"] = -2 * (ll_df["null_ll"] - ll_df["alt_ll"])
            ll_df["pval"] = chi2.sf(ll_df["lrt"], 1)
        else:
            alpha_null = 0.5 * (1 - disp) / disp
            null_ll_all = np.asarray(
                beta_binomial_logpmf(ref_array, n_array, alpha_null, alpha_null),
                dtype=np.float64,
            )
            ll_df = _group_model_arrays(
                df,
                region_col,
                null_ll_all,
                disp_scalar=disp,
                disp_array=None,
                phased=phased,
            )

    success(f"Optimized imbalance likelihood ({timeit.default_timer() - ll_start:.2f}s)")

    return ll_df


def linear_model(df: pd.DataFrame, region_col: str, phased: bool = False) -> pd.DataFrame:
    """
    Find allelic imbalance using linear allelic imbalance model,
    weighting imbalance linear with N counts

    :param df: Dataframe with allele counts
    :param region_col: Name of column to group by
    :param phased: Whether data is phased
    :return: Dataframe with imbalance likelihood
    """
    info("Running analysis with linear dispersion model")
    in_data = df[["ref_count", "N"]].to_numpy().T

    disp_start = time.time()

    with create_spinner_progress() as progress:
        progress.add_task("Optimizing dispersion parameters", total=None)
        res: OptimizeResult = minimize(
            opt_linear, x0=(0, 0), method="Nelder-Mead", args=(in_data[0], in_data[1])
        )
    disp1: float
    disp2: float
    disp1, disp2 = res["x"]
    disp_arr = np.asarray(clamp_rho(expit(disp1 + (in_data[1] * disp2))), dtype=np.float64)
    df["disp"] = disp_arr

    success(f"Optimized dispersion parameters ({time.time() - disp_start:.2f}s)")

    # Get null test
    ll_start = time.time()

    with create_spinner_progress() as progress:
        progress.add_task("Optimizing imbalance likelihood", total=None)
        if isinstance(df[region_col].dtype, pd.CategoricalDtype):
            group_df = df.groupby(region_col, sort=False)
            include_groups_supported = (
                "include_groups" in inspect.signature(group_df.apply).parameters
            )
            apply_kwargs = {"include_groups": False} if include_groups_supported else {}
            null_test = group_df.apply(
                lambda x: np.sum(
                    beta_binomial_logpmf(
                        x["ref_count"].to_numpy(),
                        x["N"].to_numpy(),
                        (0.5 * (1 - x["disp"].to_numpy()) / x["disp"].to_numpy()),
                        (0.5 * (1 - x["disp"].to_numpy()) / x["disp"].to_numpy()),
                    )
                ),
                **apply_kwargs,
            )
            alt_test = group_df.apply(lambda x: parse_opt(x, phased=phased), **apply_kwargs)
            alt_df = pd.DataFrame(alt_test.tolist(), columns=["alt_ll", "mu"], index=alt_test.index)
            ll_df = pd.concat([null_test, alt_df], axis=1).reset_index()
            ll_df.columns = [region_col, "null_ll", "alt_ll", "mu"]
            ll_df["lrt"] = -2 * (ll_df["null_ll"] - ll_df["alt_ll"])
            ll_df["pval"] = chi2.sf(ll_df["lrt"], 1)
        else:
            alpha_null = 0.5 * (1 - disp_arr) / disp_arr
            null_ll_all = np.asarray(
                beta_binomial_logpmf(
                    df["ref_count"].to_numpy(), df["N"].to_numpy(), alpha_null, alpha_null
                ),
                dtype=np.float64,
            )
            ll_df = _group_model_arrays(
                df,
                region_col,
                null_ll_all,
                disp_scalar=None,
                disp_array=disp_arr,
                phased=phased,
            )

    success(f"Optimized imbalance likelihood ({time.time() - ll_start:.2f}s)")

    return ll_df


def get_imbalance(
    in_data: pd.DataFrame | str | Path,
    min_count: int = 10,
    pseudocount: int = 1,
    method: Literal["single", "linear"] = "single",
    phased: bool = False,
    region_col: str | None = None,
    groupby: str | None = None,
) -> pd.DataFrame:
    """
    Process input data and method for finding allelic imbalance.

    **CRITICAL FUNCTION** - Main analysis entry point used by run_analysis.py

    :param in_data: Dataframe with allele counts or filepath to TSV file
    :param min_count: minimum allele count for analysis
    :param pseudocount: pseudocount to add to allele counts
    :param method: analysis method ("single" or "linear")
    :param phased: whether to use phased genotype information
    :param region_col: column name to group variants by (e.g., gene, peak)
    :param groupby: alternative grouping column (overrides region_col if provided)
    :return: DataFrame with imbalance statistics per region
    """
    model_dict: dict[str, Callable[[pd.DataFrame, str, bool], pd.DataFrame]] = {
        "single": single_model,
        "linear": linear_model,
    }

    # If preparsed dataframe or filepath
    if isinstance(in_data, pd.DataFrame):
        df = in_data
    else:
        df = pd.read_csv(
            in_data,
            sep="\t",
            dtype={
                "chrom": "category",
                "pos": np.uint32,
                "ref": "category",
                "alt": "category",
                "ref_count": np.uint16,
                "alt_count": np.uint16,
                "other_count": np.uint16,
            },
        )

    # If no region_col measure imbalance per variant
    if region_col is None:
        region_col = "variant"
        groupby = None  # no parent

        df[region_col] = df["chrom"].astype("string") + "_" + df["pos"].astype("string")

    # Process pseudocount values and filter data by min
    df[["ref_count", "alt_count"]] += pseudocount
    df["N"] = df["ref_count"] + df["alt_count"]
    df = df.loc[df["N"].ge(min_count + (2 * pseudocount)), :]

    # Get unique values based on group
    if groupby is not None:
        region_col = groupby

    keep_cols = ["chrom", "pos", "ref_count", "alt_count", "N", region_col]

    # Check validity of phasing info
    if phased:
        # Check if GT are actually phased - use error() so always shown (even in quiet mode)
        if "GT" not in df.columns:
            error("Genotypes not found: Switching to unphased model")
            phased = False
        elif len(df["GT"].unique()) <= 1:
            error(f"All genotypes {df['GT'].unique()}: Switching to unphased model")
            phased = False
        elif not any(i in ["1|0", "0|1"] for i in df["GT"].unique()):
            error(f"Expected GT as 0|1 and 1|0 but found: {df['GT'].unique()}")
            error("Switching to unphased model")
            phased = False
        else:
            # GT is indeed phased
            df["GT"] = df["GT"].str.split("|", n=1).str[0].astype(dtype=np.uint8)
            keep_cols.append("GT")

    df = df[keep_cols].drop_duplicates()

    p_df = model_dict[method](df, region_col, phased)  # Perform analysis

    # remove pseudocount
    df[["ref_count", "alt_count"]] -= pseudocount
    df["N"] -= pseudocount * 2

    snp_counts = pd.DataFrame(df[region_col].value_counts(sort=False)).reset_index()
    snp_counts.columns = [region_col, "snp_count"]

    count_alleles = (
        df[[region_col, "ref_count", "alt_count", "N"]].groupby(region_col, sort=False).sum()
    )

    merge_df = pd.merge(snp_counts, p_df, how="left", on=region_col)

    as_df = pd.merge(count_alleles, merge_df, how="left", on=region_col)
    as_df["fdr_pval"] = false_discovery_control(as_df["pval"], method="bh")

    return as_df
