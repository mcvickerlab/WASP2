"""Regression checks for cancellation at the null optimum."""

import numpy as np
import pytest

from analysis.compare_ai import compare_imbalance_between_groups


def test_balanced_centered_bulk(tmp_path):
    import wasp2_rust

    counts = tmp_path / "counts.tsv"
    counts.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        "chr1\t1\tA\tG\t0|1\tg\t75\t75\t0\n"
    )
    output = wasp2_rust.analyze_imbalance_run(
        str(counts), numeric_policy="centered", region_col="region", rho=0.005
    )
    assert output["numeric_policy"] == "centered"
    assert output["results"][0]["pval"] == 1.0


def test_centered_shared_marker_different_depths():
    counts = [np.array([x], dtype=np.uint64) for x in (16, 40, 20, 50)]
    result = compare_imbalance_between_groups(
        0.00031420726496078145, *counts, {"g": (0,)}, numeric_policy="centered"
    )
    # Separate and joint score roots at 70 decimal digits.
    assert result.pval.iloc[0] == pytest.approx(0.9999999999200003, abs=1e-12)
    assert result.mu1.iloc[0] != result.mu2.iloc[0]
    with pytest.raises(ValueError, match="one shared marker"):
        compare_imbalance_between_groups(
            0.01, *counts, {"g": (0, 0)}, numeric_policy="centered"
        )
