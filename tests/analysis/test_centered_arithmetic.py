"""Regression checks for cancellation at the null optimum and centered defaults."""

import re

import numpy as np
import pandas as pd
import pytest
from typer.testing import CliRunner

from analysis.__main__ import app as analyze_app
from analysis.compare_ai import compare_imbalance_between_groups
from analysis.run_analysis_per_donor import run_per_donor_analysis


def test_default_build_enables_bounded_linear_optimizer():
    import wasp2_rust

    assert getattr(wasp2_rust, "RESEARCH_LINEAR", False) is True
    assert wasp2_rust.research_linear_enabled() is True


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

    # Default policy (omitting numeric_policy) also uses centered for single dispersion.
    default_output = wasp2_rust.analyze_imbalance_run(str(counts), region_col="region", rho=0.005)
    assert default_output["numeric_policy"] == "centered"
    assert default_output["results"][0]["pval"] == 1.0


def test_default_auto_fallback_vs_explicit_centered_fail_closed(tmp_path):
    import wasp2_rust

    # 1. --model linear auto-falls back to wide; explicit centered fails closed.
    linear_counts = tmp_path / "linear.tsv"
    linear_counts.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        "chr1\t1\tA\tG\t0|1\tr1\t12\t8\t0\n"
        "chr1\t2\tA\tG\t0|1\tr2\t25\t25\t0\n"
        "chr1\t3\tA\tG\t0|1\tr3\t40\t60\t0\n"
    )
    lin_out = wasp2_rust.analyze_imbalance_run(
        str(linear_counts), method="linear", region_col="region"
    )
    assert lin_out["numeric_policy"] == "wide"

    runner = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})
    cli_lin = tmp_path / "cli_linear.tsv"
    res = runner.invoke(
        analyze_app,
        [
            "find-imbalance",
            str(linear_counts),
            "--model",
            "linear",
            "--region-col",
            "region",
            "-o",
            str(cli_lin),
        ],
    )
    assert res.exit_code == 0, (res.output, res.exception)
    assert cli_lin.exists()

    # 2. Zero adjusted counts (pseudocount=0) auto-fall back to wide; explicit fails closed.
    zero_counts = tmp_path / "zero.tsv"
    zero_counts.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        "chr1\t1\tA\tG\t0|1\tr1\t20\t0\t0\n"
        "chr1\t2\tA\tG\t0|1\tr2\t10\t10\t0\n"
    )
    zero_out = wasp2_rust.analyze_imbalance_run(
        str(zero_counts), pseudocount=0, region_col="region"
    )
    assert zero_out["numeric_policy"] == "wide"
    with pytest.raises(RuntimeError, match="positive after pseudocounts"):
        wasp2_rust.analyze_imbalance_run(
            str(zero_counts), pseudocount=0, region_col="region", numeric_policy="centered"
        )

    # 3. Adjusted N > 65535 (single SNP or multi-SNP region sum) auto-falls back to wide.
    deep_counts = tmp_path / "deep.tsv"
    deep_counts.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        "chr1\t1\tA\tG\t0|1\tr1\t20000\t20000\t0\n"
        "chr1\t2\tA\tG\t0|1\tr1\t20000\t20000\t0\n"
    )
    deep_out = wasp2_rust.analyze_imbalance_run(str(deep_counts), region_col="region")
    assert deep_out["numeric_policy"] == "wide"
    with pytest.raises(RuntimeError, match="65535"):
        wasp2_rust.analyze_imbalance_run(
            str(deep_counts), region_col="region", numeric_policy="centered"
        )

    # 4. Per-donor multi-SNP region sum > 65535 auto-falls back consistently across fit + test.
    donor_deep = tmp_path / "donor_deep.tsv"
    donor_deep.write_text(
        "donor_id\tchrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\n"
        "d1\tchr1\t1\tA\tG\t0|1\tr1\t20000\t20000\n"
        "d1\tchr1\t2\tA\tG\t0|1\tr1\t20000\t20000\n"
    )
    paths = run_per_donor_analysis(
        donor_deep,
        tmp_path / "donor_out.tsv",
        unit="feature",
        region_col="region",
        min_donor_observations=1,
    )
    fits = pd.read_csv(paths["dispersion"], sep="\t")
    assert fits["numeric_policy"].eq("wide").all()

    # 5. Offset mode and context calibration: default succeeds, explicit centered fails with exit 2.
    cli_off = tmp_path / "cli_offset.tsv"
    res_off_default = runner.invoke(
        analyze_app,
        [
            "find-imbalance",
            str(linear_counts),
            "--capture-offset-mode",
            "fixed-eta",
            "--capture-offset-value",
            "1.1",
            "--region-col",
            "region",
            "-o",
            str(cli_off),
        ],
    )
    assert res_off_default.exit_code == 0, (res_off_default.output, res_off_default.exception)

    res_off_explicit = runner.invoke(
        analyze_app,
        [
            "find-imbalance",
            str(linear_counts),
            "--numeric-policy",
            "centered",
            "--capture-offset-mode",
            "fixed-eta",
            "--capture-offset-value",
            "1.1",
            "-o",
            str(tmp_path / "off_fail.tsv"),
        ],
    )
    assert res_off_explicit.exit_code == 2
    assert "Centered arithmetic" in re.sub(r"\x1b\[[0-9;]*m", "", res_off_explicit.output)

    res_cal_explicit = runner.invoke(
        analyze_app,
        [
            "find-imbalance",
            str(linear_counts),
            "--numeric-policy",
            "centered",
            "--experimental-context-calibration",
            "-o",
            str(tmp_path / "cal_fail.tsv"),
        ],
    )
    assert res_cal_explicit.exit_code == 2
    assert "Centered arithmetic" in re.sub(r"\x1b\[[0-9;]*m", "", res_cal_explicit.output)


def test_centered_shared_marker_different_depths():
    counts = [np.array([x], dtype=np.uint64) for x in (16, 40, 20, 50)]
    result = compare_imbalance_between_groups(
        0.00031420726496078145, *counts, {"g": (0,)}, numeric_policy="centered"
    )
    # Separate and joint score roots at 70 decimal digits.
    assert result.pval.iloc[0] == pytest.approx(0.9999999999200003, abs=1e-12)
    assert result.mu1.iloc[0] != result.mu2.iloc[0]

    # Default policy uses centered on applicable single-marker features...
    default_result = compare_imbalance_between_groups(0.00031420726496078145, *counts, {"g": (0,)})
    assert default_result.pval.iloc[0] == pytest.approx(0.9999999999200003, abs=1e-12)
    # ...and falls back cleanly on multi-marker features instead of failing.
    multi_default = compare_imbalance_between_groups(0.01, *counts, {"g": (0, 0)})
    assert len(multi_default) == 1
    assert np.isfinite(multi_default.pval.iloc[0])

    with pytest.raises(ValueError, match="one shared marker"):
        compare_imbalance_between_groups(0.01, *counts, {"g": (0, 0)}, numeric_policy="centered")
