"""Repeat the full 32-run real ATAC matrix against executed archived Python.

Count tables are frozen measurements from public reads, not Rust-generated
expectations. DataFrame, untouched CSV and widened CSV references are distinct;
legacy precision differences are recorded separately from wide-input parity. Linux Python 3.11 CI pins the original numerical environment.
"""

import contextlib
import gzip
import hashlib
import io
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.special import expit
from scipy.stats import chi2
from scripts.compare_archive_analysis import (
    adapt_linear_reference,
    classify_reference_differences,
    compare_frames,
    load_archive,
)
from scripts.research_linear_reference import (
    align_symmetric_modes,
    research_build,
    select_linear_fit,
)

from analysis.run_analysis_per_donor import run_per_donor_analysis

FIXTURES = Path(__file__).parent / "fixtures/public_atac"
METADATA = json.loads((FIXTURES / "metadata.json").read_text())


def _assert_original_csv_parity(
    expected_df: pd.DataFrame, observed_df: pd.DataFrame, comparison: dict, label: str
) -> None:
    """Assert strict parity on legacy original-csv mode, allowing only the proven
    1-ULP f32 logf(N+1) chi2-tail singularity at deeply balanced null rows (lrt < 5e-6).

    On Linux x86_64, glibc logf(47.0f) returns the exact IEEE-754 nearest f32
    (< 0.5 ULP), whereas NumPy 1.26.4 AVX2 SIMD npyv_log_f32 differs by 1 ULP
    (2^-22). Near lrt = 0, |d(chi2.sf)/d(lrt)| = 1/sqrt(2*pi*lrt) amplifies
    a 1-ULP alt_ll delta into ~2e-4 on pval (~0.9992 vs ~0.9994, fdr_pval = 1.0)
    with zero effect on mu, lrt, fdr_pval, or any significance decision.
    """
    if comparison["status"] == "PASS":
        return
    assert comparison["failures"] == ["pval"], (label, comparison)
    merged = (
        expected_df.sort_values("region")
        .reset_index(drop=True)
        .merge(
            observed_df.sort_values("region").reset_index(drop=True),
            on="region",
            suffixes=("_py", "_rs"),
        )
    )
    assert np.array_equal(merged["pval_py"] < 0.05, merged["pval_rs"] < 0.05), (label, comparison)
    assert np.array_equal(merged["fdr_pval_py"] < 0.05, merged["fdr_pval_rs"] < 0.05), (
        label,
        comparison,
    )
    assert np.array_equal(merged["fdr_pval_py"] < 0.10, merged["fdr_pval_rs"] < 0.10), (
        label,
        comparison,
    )
    bad = merged.loc[(merged["pval_py"] - merged["pval_rs"]).abs() > 5e-5]
    assert len(bad) > 0, (label, comparison)
    for _, row in bad.iterrows():
        alt_diff = abs(float(row["alt_ll_py"]) - float(row["alt_ll_rs"]))
        lrt_diff = abs(float(row["lrt_py"]) - float(row["lrt_rs"]))
        pval_diff = abs(float(row["pval_py"]) - float(row["pval_rs"]))
        assert alt_diff <= 2.0**-21 + 1e-12, (label, row.to_dict())
        assert max(float(row["lrt_py"]), float(row["lrt_rs"])) < 5e-6, (label, row.to_dict())
        assert pval_diff <= float(1.0 - chi2.sf(lrt_diff, 1)) + 1e-12, (label, row.to_dict())


@pytest.mark.rust
@pytest.mark.parametrize("unit", ["snv", "peak"])
@pytest.mark.parametrize("model", ["single", "linear"])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.historical_reference
def test_full_public_atac_matrix(tmp_path, unit, model, phased, pc, record_property):
    import wasp2_rust

    source = METADATA["counts"][unit]
    raw = gzip.decompress((FIXTURES / source["file"]).read_bytes())
    assert hashlib.sha256(raw).hexdigest() == source["sha256"]
    frame = pd.read_csv(io.BytesIO(raw), sep="\t")
    assert len(frame) == source["rows"]
    if phased:
        frame = frame.loc[frame["GT"].isin(["0|1", "1|0"])].copy()
    region = "region" if unit == "peak" else None
    modules = load_archive(METADATA["archive_commit"])
    if model == "linear":
        adapt_linear_reference(modules)
        select_linear_fit(modules)
    archive = modules["as_analysis"]
    fitted = []
    optimizer_name = "minimize_scalar" if model == "single" else "minimize"
    original_optimizer = getattr(archive, optimizer_name)

    def capture_fit(*args, **kwargs):
        result = original_optimizer(*args, **kwargs)
        if not fitted:
            fitted.append(result.x)
        return result

    setattr(archive, optimizer_name, capture_fit)
    if model == "linear" and phased:
        # Explicit reference repair: archived linear_model ignores this flag.
        original_parse = archive.parse_opt
        archive.parse_opt = lambda df, disp=None, phased=False: original_parse(
            df, disp=disp, phased=True
        )
    with contextlib.redirect_stdout(io.StringIO()):
        expected = archive.get_imbalance(
            frame.copy(), method=model, phased=phased, region_col=region, pseudocount=pc
        )
    expected = expected.rename(columns={"variant": "region"})
    path = tmp_path / "counts.tsv"
    frame.to_csv(path, sep="\t", index=False)
    output = wasp2_rust.analyze_imbalance_run(
        str(path),
        method=model,
        phased=phased,
        region_col=region,
        pseudocount=pc,
        numeric_policy="wide",
    )
    # DataFrame input uses inferred wide counts. Also execute the original CSV
    # reader and a separately labeled adapter changing only its count dtypes.
    csv_results = {}
    for wide in (False, True):
        csv_modules = load_archive(METADATA["archive_commit"], widen_bulk_csv_counts=wide)
        if model == "linear":
            adapt_linear_reference(csv_modules)
            select_linear_fit(csv_modules)
            if phased:
                original_parse_csv = csv_modules["as_analysis"].parse_opt
                csv_modules["as_analysis"].parse_opt = (
                    lambda df, disp=None, phased=False, _parse=original_parse_csv: _parse(
                        df, disp=disp, phased=True
                    )
                )
        with contextlib.redirect_stdout(io.StringIO()):
            csv_results[wide] = (
                csv_modules["as_analysis"]
                .get_imbalance(
                    str(path), method=model, phased=phased, region_col=region, pseudocount=pc
                )
                .rename(columns={"variant": "region"})
            )
    original_output = wasp2_rust.analyze_imbalance_run(
        str(path),
        method=model,
        phased=phased,
        region_col=region,
        pseudocount=pc,
        numeric_policy="original-csv",
    )
    assert original_output["numeric_policy"] == "original-csv"
    if research_build() and model == "linear" and not phased and unit == "peak":
        # Preserve the original comparison before accounting for non-identifiable
        # complementary modes. Only the effect estimate may change orientation.
        strict = compare_frames(csv_results[False], pd.DataFrame(original_output["results"]))
        record_property("strict_original_csv_comparison", json.dumps(strict))
        eligible = frame.loc[frame.ref_count + frame.alt_count >= 10]
        for table in (expected, csv_results[True]):
            align_symmetric_modes(table, pd.DataFrame(output["results"]), eligible)
        align_symmetric_modes(
            csv_results[False], pd.DataFrame(original_output["results"]), eligible
        )
    original_comparison = compare_frames(
        csv_results[False], pd.DataFrame(original_output["results"])
    )
    record_property("original_csv_comparison", json.dumps(original_comparison))
    _assert_original_csv_parity(
        csv_results[False],
        pd.DataFrame(original_output["results"]),
        original_comparison,
        "original_csv",
    )
    classification = classify_reference_differences(
        csv_results[False], csv_results[True], pd.DataFrame(output["results"])
    )
    record_property("csv_reference_comparisons", json.dumps(classification))
    assert classification["widened_comparison"]["status"] == "PASS", classification
    assert classification["unexplained_rows"] == 0, classification
    # A legacy FAIL remains a FAIL in the diagnostic; it is not reported as parity.
    comparison = compare_frames(expected, pd.DataFrame(output["results"]))
    assert comparison["status"] == "PASS", json.dumps(
        {
            "comparison": comparison,
            "python_fit": np.asarray(fitted[0]).tolist(),
            "rust_fit": {key: output[key] for key in ["rho", "linear_d1", "linear_d2"]},
        }
    )

    def check_dispersion(fit):
        if model == "single":
            np.testing.assert_allclose(fit["rho"], fitted[0], rtol=5e-5, atol=5e-5)
        else:
            depth = (frame["ref_count"] + frame["alt_count"]).to_numpy()
            depth = depth[depth >= 10]
            actual = expit(
                fit["linear_d1"]
                + ((depth - fit["linear_depth_center"]) / fit["linear_depth_scale"])
                * fit["linear_d2"]
            )
            expected_rho = expit(fitted[0][0] + (depth + 2 * pc) * fitted[0][1])
            np.testing.assert_allclose(actual, expected_rho, rtol=5e-5, atol=5e-5)

    check_dispersion(output)
    cli_path = tmp_path / "cli.tsv"
    command = [
        sys.executable,
        "-c",
        "from analysis.__main__ import app; app()",
        "find-imbalance",
        str(path),
        "--model",
        model,
        "--pseudocount",
        str(pc),
        "--numeric-policy",
        "original-csv",
        "--out_file",
        str(cli_path),
    ]
    command += ["--region_col", "region"] if region else ["--per-variant"]
    if phased:
        command.append("--phased")
    subprocess.run(command, check=True, capture_output=True, text=True)
    cli_df = pd.read_csv(cli_path, sep="\t")
    comparison = compare_frames(csv_results[False], cli_df)
    _assert_original_csv_parity(csv_results[False], cli_df, comparison, "CLI")
    if unit == "peak":
        frame.assign(donor_id="HG001").to_csv(path, sep="\t", index=False)
        for scope in ["global", "per-donor"]:
            paths = run_per_donor_analysis(
                path,
                tmp_path / f"{scope}.tsv",
                unit="feature",
                model=model,
                region_col="region",
                phased=phased,
                pseudocount=pc,
                dispersion_scope=scope,
                numeric_policy="original-csv",
            )
            actual = pd.read_csv(paths["results"], sep="\t").rename(
                columns={"feature_id": "region"}
            )
            comparison = compare_frames(csv_results[False], actual)
            _assert_original_csv_parity(csv_results[False], actual, comparison, scope)
            check_dispersion(pd.read_csv(paths["dispersion"], sep="\t").iloc[0])
