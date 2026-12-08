"""Independent conditional-likelihood and input invariants on seeded counts.

These checks exercise finite numerical behavior, not empirical null calibration
or statistical power. The mathematical oracle uses Decimal rising factorials;
OriginalCsv is tested separately through structural and pseudocount invariants.
"""

import math
from decimal import Decimal, localcontext

import numpy as np
import pandas as pd
import pytest

pytestmark = pytest.mark.rust
STATISTICS = ["null_ll", "alt_ll", "mu", "lrt", "pval", "fdr_pval"]


def generated_counts(seed):
    rng = np.random.default_rng(seed)
    rows = []
    for region, size in enumerate([1, 3, 5, 2, 1]):
        for snp in range(size):
            depth = int(rng.integers(10, 55))
            if snp == 0 and region in {1, 2}:
                depth = 9 + region  # Exactly at and immediately above the depth cutoff.
            ref = int(rng.integers(0, depth + 1))
            if snp == 0:
                ref = max(depth // 2 + 2, int(depth * 0.8))
            if region in {0, 4}:
                depth, ref = 20, 10  # Deliberately tied p-values in separate regions.
            rows.append(
                {
                    "chrom": "chr1",
                    "pos": len(rows) + 1,
                    "ref": "A",
                    "alt": "G",
                    "region": f"r{region}",
                    "ref_count": ref,
                    "alt_count": depth - ref,
                    "GT": "0|1" if (region + snp) % 2 else "1|0",
                }
            )
    for depth in [0, 1, 9]:
        rows.append(
            {
                "chrom": "chr1",
                "pos": len(rows) + 1,
                "ref": "A",
                "alt": "G",
                "region": "below_threshold",
                "ref_count": 0,
                "alt_count": depth,
                "GT": "0|1",
            }
        )
    frame = pd.DataFrame([*rows, rows[2].copy()])
    # Input order is deliberate: sorting positions would change the first-SNP
    # reference orientation. An exact duplicate retains its genomic identity.
    frame["pos"] = 10000 - 17 * frame["pos"]
    return frame


def run_native(tmp_path, frame, name, **options):
    import wasp2_rust

    path = tmp_path / f"{name}.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return wasp2_rust.analyze_imbalance_run(str(path), region_col="region", **options)


def probability(k, n, p, rho):
    """Beta-binomial PMF without SciPy, gamma/beta kernels, or native helpers."""
    alpha = Decimal.from_float(float(p * (1 - rho) / rho))
    beta = Decimal.from_float(float((1 - p) * (1 - rho) / rho))
    result = Decimal(math.comb(n, k))
    for i in range(k):
        result *= alpha + i
    for i in range(n - k):
        result *= beta + i
    for i in range(n):
        result /= alpha + beta + i
    return result


def independent_log_likelihood(rows, mu, dispersions, phased):
    with localcontext() as context:
        context.prec = 70
        total = Decimal(0)
        first_gt = rows.iloc[0]["GT"]
        for index, (_, row) in enumerate(rows.iterrows()):
            k = int(row.ref_count)
            n = k + int(row.alt_count)
            rho = dispersions[index]
            if phased:
                p = mu if first_gt == row.GT else 1 - mu
                value = probability(k, n, p, rho)
            elif index == 0:
                value = probability(k, n, mu, rho)
            else:
                value = (probability(k, n, mu, rho) + probability(k, n, 1 - mu, rho)) / 2
            total += value.ln()
        return float(total)


def independent_bh(pvalues):
    """Definition via the minimum adjusted tail rank, including tied values."""
    order = sorted(range(len(pvalues)), key=pvalues.__getitem__)
    adjusted = [0.0] * len(order)
    for rank, index in enumerate(order):
        adjusted[index] = min(
            1.0, min(len(order) * pvalues[order[j]] / (j + 1) for j in range(rank, len(order)))
        )
    return adjusted


@pytest.mark.parametrize("seed", [19, 3107])
@pytest.mark.parametrize(
    "model,rho", [("single", 1e-7), ("single", 0.15), ("single", 0.99), ("linear", None)]
)
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("pc", [0, 1])
def test_seeded_multisnp_likelihood_counts_chi_square_and_bh(
    tmp_path, seed, model, rho, phased, pc
):
    counts = generated_counts(seed)
    fixed = (
        {"rho": rho}
        if model == "single"
        else {
            "linear_d1": -3.0,
            "linear_d2": 0.02,
            "linear_depth_center": 0.0,
            "linear_depth_scale": 1.0,
        }
    )
    output = run_native(
        tmp_path,
        counts,
        "generated",
        numeric_policy="wide",
        method=model,
        phased=phased,
        pseudocount=pc,
        **fixed,
    )
    assert output["effective_phased"] is phased
    raw_depth = counts.ref_count + counts.alt_count
    kept = counts.loc[raw_depth >= 10].drop_duplicates()
    observed = sorted(output["results"], key=lambda row: row["region"])
    assert {r["region"] for r in observed} == set(kept.region)
    assert output["n_observations"] == len(kept)
    for result in observed:
        rows = kept.loc[kept.region == result["region"]].copy()
        assert result["ref_count"] == int(rows.ref_count.sum())
        assert result["alt_count"] == int(rows.alt_count.sum())
        assert result["N"] == int((rows.ref_count + rows.alt_count).sum())
        assert result["snp_count"] == len(rows)
        raw_n = (rows.ref_count + rows.alt_count).to_numpy()
        dispersions = (
            [rho] * len(rows)
            if model == "single"
            else [1 / (1 + math.exp(-(-3 + 0.02 * n))) for n in raw_n]
        )
        rows[["ref_count", "alt_count"]] += pc
        # The balanced null is a per-SNP likelihood sum, not a marginalized phase model.
        with localcontext() as context:
            context.prec = 70
            null = float(
                sum(
                    (
                        probability(
                            int(row.ref_count), int(row.ref_count + row.alt_count), 0.5, r
                        ).ln()
                        for (_, row), r in zip(rows.iterrows(), dispersions, strict=True)
                    ),
                    Decimal(0),
                )
            )
        alt = independent_log_likelihood(rows, result["mu"], dispersions, phased)
        np.testing.assert_allclose(
            [result["null_ll"], result["alt_ll"]], [null, alt], rtol=5e-5, atol=5e-5
        )
        assert 0 < result["mu"] < 1
        assert all(math.isfinite(result[field]) for field in STATISTICS)
        assert result["lrt"] == pytest.approx(
            max(0, -2 * (result["null_ll"] - result["alt_ll"])), abs=1e-12, rel=1e-12
        )
        assert result["pval"] == pytest.approx(
            math.erfc(math.sqrt(result["lrt"] / 2)), abs=1e-12, rel=1e-10
        )
    np.testing.assert_allclose(
        [r["fdr_pval"] for r in observed],
        independent_bh([r["pval"] for r in observed]),
        rtol=1e-12,
        atol=1e-12,
    )


@pytest.mark.parametrize("policy", ["original-csv", "wide"])
def test_complementing_all_phase_labels_keeps_first_snp_orientation(tmp_path, policy):
    counts = generated_counts(91)
    opposite = counts.assign(GT=counts.GT.map({"0|1": "1|0", "1|0": "0|1"}))
    options = {"numeric_policy": policy, "rho": 0.15, "phased": True, "pseudocount": 1}
    first = run_native(tmp_path, counts, "first", **options)
    second = run_native(tmp_path, opposite, "opposite", **options)
    assert first == second


def test_unphased_nonanchor_swap_and_anchor_complement_have_expected_orientation(tmp_path):
    counts = pd.DataFrame(
        {
            "chrom": ["chr1"] * 3,
            "pos": [303, 101, 202],
            "ref": ["A"] * 3,
            "alt": ["G"] * 3,
            "region": ["peak"] * 3,
            "ref_count": [18, 4, 25],
            "alt_count": [2, 16, 5],
        }
    )
    options = {"numeric_policy": "wide", "rho": 0.15, "phased": False, "pseudocount": 1}
    original = run_native(tmp_path, counts, "original", **options)["results"][0]
    for index in [1, 0]:
        changed = counts.copy()
        changed.loc[index, ["ref_count", "alt_count"]] = counts.loc[
            index, ["alt_count", "ref_count"]
        ].to_numpy()
        actual = run_native(tmp_path, changed, f"swap{index}", **options)["results"][0]
        assert actual["mu"] == pytest.approx(
            original["mu"] if index else 1 - original["mu"], abs=5e-5, rel=5e-5
        )
        np.testing.assert_allclose(
            [actual[k] for k in ["null_ll", "alt_ll", "lrt", "pval"]],
            [original[k] for k in ["null_ll", "alt_ll", "lrt", "pval"]],
            rtol=5e-5,
            atol=5e-5,
        )
        assert actual["N"] == original["N"]
        assert actual["snp_count"] == original["snp_count"]
        assert actual["ref_count"] == int(changed.ref_count.sum())
        assert actual["alt_count"] == int(changed.alt_count.sum())


@pytest.mark.parametrize("policy", ["original-csv", "wide"])
@pytest.mark.parametrize("phased", [False, True])
def test_pseudocount_matches_explicit_augmented_input_and_threshold(tmp_path, policy, phased):
    counts = generated_counts(902)
    augmented = counts.copy()
    augmented[["ref_count", "alt_count"]] += 1
    options = {"numeric_policy": policy, "rho": 0.15, "phased": phased}
    first = run_native(tmp_path, counts, "pseudocount", pseudocount=1, min_count=10, **options)
    second = run_native(tmp_path, augmented, "explicit", pseudocount=0, min_count=12, **options)
    left = {r["region"]: r for r in first["results"]}
    right = {r["region"]: r for r in second["results"]}
    assert left.keys() == right.keys()
    assert "below_threshold" not in left
    for region, result in left.items():
        assert [result[k] for k in STATISTICS] == [right[region][k] for k in STATISTICS]
        for column in ["ref_count", "alt_count"]:
            assert right[region][column] == result[column] + result["snp_count"]
        assert right[region]["N"] == result["N"] + 2 * result["snp_count"]


@pytest.mark.parametrize("depth", [10, 20])
@pytest.mark.parametrize("rho", [0.01, 0.2])
def test_exact_finite_null_mass_and_conditional_likelihood_grid(
    tmp_path, depth, rho, record_property
):
    """Measure finite-null size; discrete low-count p-values need not be uniform."""
    counts = pd.DataFrame(
        {
            "chrom": ["chr1"] * (depth + 1),
            "pos": range(1, depth + 2),
            "ref": ["A"] * (depth + 1),
            "alt": ["G"] * (depth + 1),
            "region": [str(k) for k in range(depth + 1)],
            "ref_count": range(depth + 1),
            "alt_count": [depth - k for k in range(depth + 1)],
        }
    )
    result = run_native(
        tmp_path, counts, "null_support", numeric_policy="wide", rho=rho, pseudocount=0, min_count=0
    )
    rows = {int(r["region"]): r for r in result["results"]}
    with localcontext() as context:
        context.prec = 70
        weights = [probability(k, depth, 0.5, rho) for k in range(depth + 1)]
        assert abs(sum(weights) - 1) < Decimal("1e-50")
        rejection_size = sum(weight for k, weight in enumerate(weights) if rows[k]["pval"] < 0.05)
        # An independent interior grid catches poor effect fits without imposing
        # global or boundary precision beyond the archived bounded optimizer.
        for k, row in rows.items():
            grid_best = max(probability(k, depth, j / 100, rho) for j in range(1, 100))
            assert row["alt_ll"] + 5e-5 >= float(grid_best.ln())
            assert row["pval"] == pytest.approx(rows[depth - k]["pval"], abs=5e-5, rel=5e-5)
    record_property("exact_fixed_rho_null_rejection_probability_at_0.05", float(rejection_size))
    record_property(
        "calibration_scope", "Single-SNP finite support, known rho; not fitted-nuisance calibration"
    )
