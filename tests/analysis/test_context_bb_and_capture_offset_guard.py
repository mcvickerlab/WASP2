"""Tests for anti-double-correction guard between Context-BB and capture-offset modes
plus 0-ULP default find-imbalance invariance.
"""

from __future__ import annotations

import os
import subprocess
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from typer.testing import CliRunner

from analysis.__main__ import app
from analysis.run_analysis import run_ai_analysis


def _write_counts_tsv(path: Path, n_loci: int = 40) -> None:
    rng = np.random.default_rng(202612)
    lines = ["chrom\tpos\tref\talt\tGT\tref_count\talt_count\tother_count\tregion"]
    for i in range(n_loci):
        theta = 0.50 if i < 32 else 0.78
        ac = int(rng.binomial(120, theta))
        rc = 120 - ac
        lines.append(f"chr1\t{1000 + i * 500}\tA\tG\t0|1\t{rc}\t{ac}\t0\tpeak_{i:03d}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.mark.parametrize(
    "offset_kwargs",
    [
        {"capture_offset_mode": "fixed-eta", "capture_offset_value": 1.05},
        {"capture_offset_mode": "fixed-log-eta", "capture_offset_value": 0.05},
        {"capture_offset_mode": "sidecar", "capture_offset_file": "dummy.tsv"},
        {"capture_offset_mode": "none", "capture_offset_value": 1.05},
        {"capture_offset_mode": "none", "capture_offset_file": "dummy.tsv"},
    ],
)
def test_context_bb_and_capture_offset_are_strictly_mutually_exclusive(
    tmp_path: Path, offset_kwargs: dict
) -> None:
    counts_tsv = tmp_path / "counts.tsv"
    _write_counts_tsv(counts_tsv)
    with pytest.raises(ValueError, match="mutually_exclusive_bias_correction"):
        run_ai_analysis(
            count_file=counts_tsv,
            experimental_context_calibration=True,
            reference=str(tmp_path / "ref.fa"),
            calibration_mode="loco-in-assay",
            **offset_kwargs,
        )


def test_cli_rejects_simultaneous_context_bb_and_capture_offset(tmp_path: Path) -> None:
    counts_tsv = tmp_path / "counts.tsv"
    _write_counts_tsv(counts_tsv)
    runner = CliRunner()
    res = runner.invoke(
        app,
        [
            "find-imbalance",
            str(counts_tsv),
            "--experimental-context-calibration",
            "--reference",
            str(tmp_path / "ref.fa"),
            "--calibration-mode",
            "loco-in-assay",
            "--capture-offset-mode",
            "fixed-eta",
            "--capture-offset-value",
            "1.05",
        ],
    )
    assert res.exit_code != 0
    assert "mutually_exclusive_bias_correction" in (res.stdout + res.stderr)


def test_default_find_imbalance_zero_ulp_invariance(tmp_path: Path) -> None:
    counts_tsv = tmp_path / "counts.tsv"
    _write_counts_tsv(counts_tsv, n_loci=60)

    out_default = tmp_path / "default.tsv"
    run_ai_analysis(count_file=counts_tsv, region_col="region", out_file=str(out_default))

    out_explicit = tmp_path / "explicit_none.tsv"
    run_ai_analysis(
        count_file=counts_tsv,
        region_col="region",
        out_file=str(out_explicit),
        capture_offset_mode="none",
        experimental_context_calibration=False,
    )

    df_def = pl.read_csv(out_default, separator="\t").sort("region")
    df_exp = pl.read_csv(out_explicit, separator="\t").sort("region")
    assert df_def.columns == df_exp.columns
    assert df_def.height == df_exp.height
    for col in ("mu", "pval", "fdr_pval"):
        if col in df_def.columns:
            a = df_def[col].to_numpy()
            b = df_exp[col].to_numpy()
            assert np.array_equal(a.view(np.uint64), b.view(np.uint64)), f"ULP drift in {col}"

    baseline_cli = os.environ.get("WASP2_BASELINE_ANALYZE_CLI")
    if baseline_cli and Path(baseline_cli).is_file():
        out_base = tmp_path / "baseline_cli.tsv"
        subprocess.check_call(
            [
                baseline_cli,
                "find-imbalance",
                str(counts_tsv),
                "--region-col",
                "region",
                "--out_file",
                str(out_base),
            ]
        )
        df_base = pl.read_csv(out_base, separator="\t").sort("region")
        assert df_def.columns == df_base.columns
        for col in ("mu", "pval", "fdr_pval"):
            if col in df_def.columns:
                a = df_def[col].to_numpy()
                b = df_base[col].to_numpy()
                assert np.array_equal(a.view(np.uint64), b.view(np.uint64)), (
                    f"CLI ULP drift in {col}"
                )
