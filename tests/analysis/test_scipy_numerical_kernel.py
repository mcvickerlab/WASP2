"""Strict Python compatibility and independent numerical-stability checks.

Conditional expectations execute archived Python in the current environment.
The original frozen Mac expectations remain unchanged and are additionally
checked in their pinned environment; neither oracle is generated from Rust.
The high-depth checks use SciPy's log PMF as an independent mathematical oracle;
they do not claim compatibility with the archive's underflowing product loop.
"""

import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy
from scipy.stats import betabinom
from scripts.compare_archive_analysis import compare_frames, fixed_bulk_reference

REFERENCE = json.loads(
    (Path(__file__).parent / "fixtures/real_atac_optimizer_reference.json").read_text()
)


@pytest.mark.rust
@pytest.mark.parametrize("case", REFERENCE["cases"], ids=lambda case: case["name"])
@pytest.mark.historical_reference
def test_fixed_real_atac_matches_native_python_and_frozen_mac(tmp_path, case):
    import wasp2_rust

    counts_file = tmp_path / "counts.tsv"
    pd.DataFrame(case["counts"]).to_csv(counts_file, sep="\t", index=False)
    output = wasp2_rust.analyze_imbalance_run(
        str(counts_file),
        numeric_policy="wide",
        method=case["method"],
        phased=case["phased"],
        pseudocount=case["pseudocount"],
        region_col="region",
        **case["fixed_dispersion"],
    )
    expected = fixed_bulk_reference(case)
    comparison = compare_frames(expected, pd.DataFrame(output["results"]))
    assert comparison["status"] == "PASS", comparison
    # Preserve the original frozen Mac expectations without applying its
    # compiler/library bit patterns to another platform's archived Python.
    if (platform.system(), platform.machine(), np.__version__, scipy.__version__) == (
        "Darwin",
        "arm64",
        "1.26.4",
        "1.13.1",
    ):
        frozen = compare_frames(pd.DataFrame(case["expected"]), pd.DataFrame(output["results"]))
        assert frozen["status"] == "PASS", frozen


@pytest.mark.rust
@pytest.mark.parametrize("rho", [1e-8, 0.1, 0.99])
@pytest.mark.parametrize("ref_count,total", [(0, 10), (10, 10), (1, 1000), (500, 1000)])
def test_fixed_dispersion_null_logpmf_matches_scipy(tmp_path, rho, ref_count, total):
    import wasp2_rust

    counts_file = tmp_path / "counts.tsv"
    pd.DataFrame(
        [
            {
                "chrom": "chr1",
                "pos": 101,
                "ref": "A",
                "alt": "G",
                "region": "peak",
                "ref_count": ref_count,
                "alt_count": total - ref_count,
            }
        ]
    ).to_csv(counts_file, sep="\t", index=False)
    output = wasp2_rust.analyze_imbalance_run(
        str(counts_file),
        numeric_policy="wide",
        method="single",
        phased=False,
        pseudocount=0,
        region_col="region",
        rho=rho,
    )
    actual = output["results"][0]["null_ll"]
    shape = 0.5 * (1.0 - rho) / rho
    expected = betabinom.logpmf(ref_count, total, shape, shape)
    assert np.isfinite(actual)
    assert np.isclose(actual, expected, rtol=5e-5, atol=5e-5)


@pytest.mark.rust
def test_many_high_depth_unphased_observations_remain_finite(tmp_path):
    import wasp2_rust

    # Unique positions ensure these are distinct retained observations. A long
    # product underflows even though the equivalent log likelihood is finite.
    total = 100_000
    ref_counts = np.arange(200, dtype=np.int64) + 2000
    counts_file = tmp_path / "counts.tsv"
    pd.DataFrame(
        {
            "chrom": "chr1",
            "pos": np.arange(200) + 101,
            "ref": "A",
            "alt": "G",
            "region": "peak",
            "ref_count": ref_counts,
            "alt_count": total - ref_counts,
        }
    ).to_csv(counts_file, sep="\t", index=False)
    rho = 0.1
    output = wasp2_rust.analyze_imbalance_run(
        str(counts_file),
        numeric_policy="wide",
        method="single",
        phased=False,
        pseudocount=0,
        region_col="region",
        rho=rho,
    )
    result = output["results"][0]
    assert result["snp_count"] == len(ref_counts)
    assert all(np.isfinite(result[key]) for key in ["mu", "null_ll", "alt_ll", "pval"])
    assert 0.0 < result["mu"] < 1.0
    shape = 0.5 * (1.0 - rho) / rho
    expected_null = np.sum(betabinom.logpmf(ref_counts, total, shape, shape))
    assert np.isclose(result["null_ll"], expected_null, rtol=5e-5, atol=5e-5)

    alpha = result["mu"] * (1.0 - rho) / rho
    beta = (1.0 - result["mu"]) * (1.0 - rho) / rho
    forward = betabinom.logpmf(ref_counts, total, alpha, beta)
    reverse = betabinom.logpmf(ref_counts, total, beta, alpha)
    expected_alt = forward[0] + np.sum(np.logaddexp(forward[1:], reverse[1:]) - np.log(2.0))
    assert np.isclose(result["alt_ll"], expected_alt, rtol=5e-5, atol=5e-5)
    product = 1.0
    for p1, p2 in zip(np.exp(forward[1:]), np.exp(reverse[1:]), strict=True):
        product = 0.5 * (product * p1) + 0.5 * (product * p2)
    assert product == 0.0


def decimal_beta_binomial_logpmf(k, n, alpha, beta):
    """Independent rising-factorial PMF; no SciPy or gamma/beta function reuse."""
    from decimal import Decimal, localcontext
    from math import comb

    with localcontext() as context:
        context.prec = 70
        a, b = Decimal(str(alpha)), Decimal(str(beta))
        value = Decimal(comb(n, k))
        for i in range(k):
            value *= a + i
        for i in range(n - k):
            value *= b + i
        for i in range(n):
            value /= a + b + i
        return float(value.ln())


@pytest.mark.rust
@pytest.mark.parametrize("ref_count,total", [(0, 0), (0, 14), (4, 8), (7, 14), (14, 14)])
def test_likelihood_precision_against_independent_decimal(tmp_path, ref_count, total):
    import wasp2_rust
    from analysis.as_analysis import opt_prob

    rho, alpha = 0.1, 4.5
    expected = decimal_beta_binomial_logpmf(ref_count, total, alpha, alpha)
    vector = opt_prob(
        0.5, rho, np.array([ref_count], dtype=np.uint64), np.array([total], dtype=np.uint64)
    )
    scalar = opt_prob(0.5, rho, np.uint64(ref_count), np.uint64(total))
    assert float(np.asarray(vector).item()) == scalar
    assert scalar == pytest.approx(-expected, abs=1e-12, rel=1e-12)
    path = tmp_path / "counts.tsv"
    pd.DataFrame(
        {
            "chrom": ["chr1"],
            "pos": [101],
            "ref": ["A"],
            "alt": ["G"],
            "region": ["peak"],
            "ref_count": [ref_count],
            "alt_count": [total - ref_count],
        }
    ).to_csv(path, sep="\t", index=False)
    result = wasp2_rust.analyze_imbalance_run(
        str(path),
        method="single",
        min_count=0,
        pseudocount=0,
        region_col="region",
        rho=rho,
        numeric_policy="wide",
    )["results"][0]
    assert result["null_ll"] == pytest.approx(expected, abs=1e-12, rel=1e-12)
    if 2 * ref_count == total:
        assert result["alt_ll"] == pytest.approx(result["null_ll"], abs=1e-12, rel=1e-12)
        assert result["pval"] == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("first_ref,symmetric", [(3, True), (4, False)])
def test_unphased_anchor_symmetry_is_conditional(first_ref, symmetric):
    from analysis.as_analysis import opt_unphased_dp

    rho = 0.1
    ref = np.array([first_ref, 1, 0, 0, 0], dtype=np.uint64)
    depth = np.array([6, 20, 0, 0, 1], dtype=np.uint64)
    values = []
    for mu in (0.2, 0.8):
        expected_first = decimal_beta_binomial_logpmf(
            int(ref[0]), int(depth[0]), mu * 9, (1 - mu) * 9
        )
        rest = [
            np.logaddexp(
                decimal_beta_binomial_logpmf(int(k), int(n), mu * 9, (1 - mu) * 9),
                decimal_beta_binomial_logpmf(int(k), int(n), (1 - mu) * 9, mu * 9),
            )
            - np.log(2)
            for k, n in zip(ref[1:], depth[1:], strict=True)
        ]
        expected = -expected_first - sum(rest)
        actual = opt_unphased_dp(mu, rho, ref[:1], depth[:1], ref[1:], depth[1:])
        assert actual == pytest.approx(expected, abs=1e-12, rel=1e-12)
        values.append(actual)
    if symmetric:
        assert values[0] == pytest.approx(values[1], abs=1e-12, rel=1e-12)
    else:
        assert abs(values[0] - values[1]) > 1.0


@pytest.mark.historical_reference
def test_untouched_archive_balanced_precision_defect_is_reported(tmp_path):
    from scripts.compare_archive_analysis import load_archive

    path = tmp_path / "balanced.tsv"
    pd.DataFrame(
        {
            "chrom": ["chr1"],
            "pos": [101],
            "ref": ["A"],
            "alt": ["G"],
            "region": ["peak"],
            "ref_count": [7],
            "alt_count": [7],
            "other_count": [0],
        }
    ).to_csv(path, sep="\t", index=False)
    narrow = load_archive()["as_analysis"].get_imbalance(
        str(path), region_col="region", min_count=0, pseudocount=0
    )
    wide = load_archive(widen_bulk_csv_counts=True)["as_analysis"].get_imbalance(
        str(path), region_col="region", min_count=0, pseudocount=0
    )
    assert float(narrow.pval.iloc[0]) < 0.9999
    assert float(wide.pval.iloc[0]) == 1.0
    assert compare_frames(narrow, wide)["status"] == "FAIL"


@pytest.mark.rust
@pytest.mark.parametrize("ref_count,alt_count,pc", [(40000, 40000, 1), (65536, 65537, 0)])
def test_wide_bulk_counts_preserve_raw_outputs_and_fitting_depth(
    tmp_path, ref_count, alt_count, pc
):
    import wasp2_rust

    path = tmp_path / "counts.tsv"
    pd.DataFrame(
        {
            "chrom": ["chr1"],
            "pos": [101],
            "ref": ["A"],
            "alt": ["G"],
            "region": ["peak"],
            "ref_count": [ref_count],
            "alt_count": [alt_count],
        }
    ).to_csv(path, sep="\t", index=False)
    rho = 0.1
    result = wasp2_rust.analyze_imbalance_run(
        str(path), method="single", min_count=0, pseudocount=pc, region_col="region", rho=rho
    )["results"][0]
    assert (result["ref_count"], result["alt_count"], result["N"]) == (
        ref_count,
        alt_count,
        ref_count + alt_count,
    )
    shape = 0.5 * (1 - rho) / rho
    expected_null = betabinom.logpmf(
        np.uint64(ref_count + pc), np.uint64(ref_count + alt_count + 2 * pc), shape, shape
    )
    assert result["null_ll"] == pytest.approx(expected_null, abs=1e-9, rel=1e-9)


@pytest.mark.rust
@pytest.mark.parametrize(
    "ref,total,expected",
    [
        (0, 10, -5.8465224200188715),
        (4, 10, -1.6725316728504964),
        (100, 200, -3.8688931555174086),
        (1000, 2000, -6.104445073873304),
    ],
)
def test_original_csv_fixed_null_preserves_uint16_dispatch(tmp_path, ref, total, expected):
    import wasp2_rust

    path = tmp_path / "counts.tsv"
    pd.DataFrame(
        [
            {
                "chrom": "chr1",
                "pos": 1,
                "ref": "A",
                "alt": "G",
                "ref_count": ref,
                "alt_count": total - ref,
                "region": "r",
            }
        ]
    ).to_csv(path, sep="\t", index=False)
    rho = 0.03
    result = wasp2_rust.analyze_imbalance_run(
        str(path), region_col="region", rho=rho, pseudocount=0, numeric_policy="original-csv"
    )
    # Independently frozen UInt16 array results from the pinned archive runtime.
    assert result["numeric_policy"] == "original-csv"
    assert abs(result["results"][0]["null_ll"] - expected) < 1e-10


@pytest.mark.rust
@pytest.mark.parametrize(
    "total,pc,policy",
    [(65534, 0, "original-csv"), (65535, 0, "wide"), (65533, 1, "wide"), (100000, 0, "wide")],
)
def test_original_csv_policy_selects_one_safe_contract_for_entire_run(tmp_path, total, pc, policy):
    import wasp2_rust

    path = tmp_path / "counts.tsv"
    pd.DataFrame(
        [
            {
                "chrom": "chr1",
                "pos": pos,
                "ref": "A",
                "alt": "G",
                "ref_count": r,
                "alt_count": n - r,
                "region": str(pos),
            }
            for pos, r, n in [(1, 4, 10), (2, total // 2, total)]
        ]
    ).to_csv(path, sep="\t", index=False)
    result = wasp2_rust.analyze_imbalance_run(
        str(path), region_col="region", rho=0.03, pseudocount=pc, numeric_policy="original-csv"
    )
    assert result["numeric_policy"] == policy
    low = next(row for row in result["results"] if row["region"] == "1")
    shape = 0.5 * (1 - 0.03) / 0.03
    expected = (
        -1.6725316728504964  # Independently measured historical UInt16 kernel.
        if policy == "original-csv"
        else betabinom.logpmf(
            np.array([4 + pc], dtype=np.uint64),
            np.array([10 + 2 * pc], dtype=np.uint64),
            shape,
            shape,
        )[0]
    )
    assert abs(low["null_ll"] - expected) < 1e-10


def test_python_uint16_kernel_has_explicit_historical_array_scalar_dispatch():
    import sys

    from analysis.as_analysis import beta_binomial_logpmf

    # Measured independently with NumPy 1.26.4 / SciPy 1.13.1 on both Linux
    # manylinux (non-contracted Cephes) and macOS arm64 (FMA-contracted Cephes).
    # Re-running the archived source under NumPy 2 changes k-loc promotion.
    ref = np.array([0, 4, 100, 1000, 65530], dtype=np.uint16)
    depth = np.array([10, 10, 200, 2000, 65534], dtype=np.uint16)
    if sys.platform == "linux":
        arrays = np.array(
            [
                -5.8465224200188715,
                -1.6725316728504964,
                -3.8688931555174086,
                -6.104445073875123,
                -120.11274213265426,
            ]
        )
        scalars = np.array(
            [
                -5.8465224833716256,
                -1.6725316159166894,
                -3.8688917017021787,
                -6.104395820466035,
                -120.11274131227549,
            ]
        )
    else:
        arrays = np.array(
            [
                -5.8465224200188715,
                -1.6725316728504964,
                -3.8688931555174086,
                -6.104445073873304,
                -120.11274213277068,
            ]
        )
        scalars = np.array(
            [
                -5.8465224833716256,
                -1.6725316159166894,
                -3.8688917017021787,
                -6.1043958204642159,
                -120.1127413123919,
            ]
        )
    shape = 0.5 * (1 - 0.03) / 0.03
    observed = beta_binomial_logpmf(ref, depth, shape, shape)
    scalar = np.array(
        [beta_binomial_logpmf(k, n, shape, shape) for k, n in zip(ref, depth, strict=True)]
    )
    np.testing.assert_allclose(observed, arrays, rtol=0, atol=1e-10)
    np.testing.assert_allclose(scalar, scalars, rtol=0, atol=1e-10)


def test_python_wide_kernel_uses_stable_large_depth_masses():
    from analysis.as_analysis import beta_binomial_logpmf

    ref = np.array([0, 1000, 40000, 100000], dtype=np.uint64)
    depth = np.array([10, 2000, 80000, 100000], dtype=np.uint64)
    shape = 0.5 * (1 - 0.03) / 0.03
    actual = beta_binomial_logpmf(ref, depth, shape, shape)
    old = betabinom.logpmf(ref, depth, shape, shape)
    np.testing.assert_array_equal(actual[:2], old[:2])
    # Independent recurrence from the two rising numerator factors.
    import math

    for k, n, observed in zip(ref[2:], depth[2:], actual[2:], strict=True):
        k, n = int(k), int(n)
        expected = math.fsum(
            math.log((1 + (n - k) / (i + 1)) * (shape + i) / (2 * shape + i))
            if i < k
            else math.log((shape + i - k) / (2 * shape + i))
            for i in range(n)
        )
        assert abs(observed - expected) < 1e-8


@pytest.mark.rust
def test_internal_native_logbeta_batch_retains_order_and_domain_checks():
    import wasp2_rust

    np.testing.assert_allclose(
        wasp2_rust.compat_betaln([1.0, 2.0, 0.5], [1.0, 3.0, 0.5]),
        [0.0, -np.log(12.0), np.log(np.pi)],
        rtol=0,
        atol=1e-14,
    )
    assert wasp2_rust.compat_betaln([], []) == []
    for left, right in [
        ([1.0], []),
        ([0.0], [1.0]),
        ([float("nan")], [1.0]),
        ([1.0], [float("inf")]),
        ([-1.0], [1.0]),
    ]:
        with pytest.raises(ValueError):
            wasp2_rust.compat_betaln(left, right)


@pytest.mark.rust
@pytest.mark.parametrize("policy", ["wide", "original-csv"])
def test_linear_small_dispersion_converges_to_binomial_lrt(tmp_path, policy):
    import wasp2_rust

    path = tmp_path / "counts.tsv"
    path.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\tregion\nchr1\t1\tA\tG\t10\t6\tgene\n"
    )
    result = wasp2_rust.analyze_imbalance_run(
        str(path),
        method="linear",
        region_col="region",
        numeric_policy=policy,
        linear_d1=-42.735830898399584,
        linear_d2=0.0,
        linear_depth_center=0.0,
        linear_depth_scale=1.0,
        pseudocount=1,
    )["results"][0]
    assert result["null_ll"] <= result["alt_ll"] <= 0
    assert abs(result["pval"] - 0.3437614098975138) < 1e-8


@pytest.mark.parametrize("dtype", [np.uint16, np.uint64])
@pytest.mark.parametrize("shared", [True, False])
def test_two_balanced_groups_have_exactly_zero_likelihood_gain(dtype, shared):
    from analysis.compare_ai import (
        compare_imbalance_between_groups,
        compare_imbalance_between_groups_diff_snps,
    )

    rho = 0.0001857016747813126
    k1, n1, k2, n2 = (np.array(x, dtype=dtype) for x in ([18, 19], [36, 36], [28, 28], [56, 56]))
    groups = {"balanced": (0,), "unequal": (1,)}
    if shared:
        frame = compare_imbalance_between_groups(rho, k1, n1, k2, n2, groups)
    else:
        frame = compare_imbalance_between_groups_diff_snps(
            rho, k1, n1, None, groups, k2, n2, None, groups
        )
    result = frame.set_index("region")
    row = result.loc["balanced"]
    assert row.mu1 == row.mu2 == row.combined_mu == 0.5
    assert row.alt_ll == row.null_ll < 0
    assert row.pval == row.fdr_pval == 1
    assert result.loc["unequal", "pval"] < 1
