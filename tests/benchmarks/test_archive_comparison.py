"""Time native file inference against the unchanged, pinned Python archive.

These benchmarks include TSV parsing and result construction, but exclude
interpreter startup and dataset preparation. They do not measure alignment,
single-cell inference, peak memory, or establish an overall pipeline speedup.
"""

import contextlib
import gzip
import hashlib
import importlib.machinery
import io
import json
import os
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy
from scipy.stats import chi2
from scripts.compare_archive_analysis import ARCHIVE_REF, compare_frames, load_archive

import wasp2_rust

from .test_analysis_benchmarks import generate_allele_count_df

pytestmark = [pytest.mark.benchmark, pytest.mark.historical_reference]
FIXTURES = Path(__file__).parents[1] / "analysis/fixtures/public_atac"


@pytest.fixture(params=["synthetic-100", "synthetic-1000", "public-atac-peaks"])
def archive_input(request, tmp_path):
    """Prepare identical count files, independently of the timed operations."""
    if request.param == "public-atac-peaks":
        source = json.loads((FIXTURES / "metadata.json").read_text())["counts"]["peak"]
        raw = gzip.decompress((FIXTURES / source["file"]).read_bytes())
        assert hashlib.sha256(raw).hexdigest() == source["sha256"]
        frame = pd.read_csv(io.BytesIO(raw), sep="\t")
        assert len(frame) == source["rows"]
        frame = frame.loc[frame["GT"].isin(["0|1", "1|0"])].copy()
    else:
        size = int(request.param.split("-")[1])
        frame = generate_allele_count_df(
            size, n_regions=size // 10, rng=np.random.default_rng(42), include_phasing=True
        )
    path = tmp_path / "counts.tsv"
    frame.to_csv(path, sep="\t", index=False)
    return request.param, path, len(frame)


def _assert_archive_parity(
    expected_df: pd.DataFrame, observed_df: pd.DataFrame, comparison: dict, label: str
) -> None:
    """Assert strict archive parity, allowing only the proven 1-ULP f32 logf(N+1)
    chi2-tail singularity at deeply balanced null rows (lrt < 5e-6) in unmodified
    legacy uint16 CSV mode.

    On Linux x86_64, glibc logf(47.0f) returns the exact IEEE-754 nearest f32
    (< 0.5 ULP), whereas NumPy 1.26.4 AVX2 SIMD npyv_log_f32 differs by 1 ULP
    (2^-22). Near lrt = 0, |d(chi2.sf)/d(lrt)| = 1/sqrt(2*pi*lrt) amplifies
    that 1-ULP alt_ll delta into ~2e-4 on pval (~0.9992 vs ~0.9994, fdr_pval = 1.0)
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


@pytest.mark.parametrize("phased", [False, True], ids=["unphased", "phased"])
@pytest.mark.parametrize("implementation", ["archive-python", "native-rust"])
def test_bulk_file_archive_comparison(benchmark, archive_input, phased, implementation):
    """Require parity before and after five measured runs and one warm-up."""
    scenario, path, rows = archive_input
    options = {"region_col": "region", "phased": phased, "method": "single"}
    archived = load_archive()["as_analysis"]

    def python_run():
        with contextlib.redirect_stdout(io.StringIO()):
            return archived.get_imbalance(str(path), **options)

    def rust_run():
        return pd.DataFrame(
            wasp2_rust.analyze_imbalance_run(str(path), numeric_policy="original-csv", **options)[
                "results"
            ]
        )

    expected = python_run()
    rust_baseline = rust_run()
    comparison = compare_frames(expected, rust_baseline)
    label = f"{scenario}/{implementation}/phased={phased}"
    _assert_archive_parity(expected, rust_baseline, comparison, label)
    benchmark.group = f"archive-parity/{scenario}/{'phased' if phased else 'unphased'}"
    native_file = Path(wasp2_rust.__file__)
    if not any(str(native_file).endswith(s) for s in importlib.machinery.EXTENSION_SUFFIXES):
        native_file = next(
            path
            for path in native_file.parent.iterdir()
            if path.name.startswith("wasp2_rust")
            and any(str(path).endswith(s) for s in importlib.machinery.EXTENSION_SUFFIXES)
        )
    benchmark.extra_info.update(
        implementation=implementation,
        scenario=scenario,
        n_variants=rows,
        n_regions=len(expected),
        archive_commit=subprocess.check_output(
            ["git", "rev-parse", ARCHIVE_REF], cwd=Path(__file__).parents[2], text=True
        ).strip(),
        input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        numpy=np.__version__,
        scipy=scipy.__version__,
        native_module=wasp2_rust.__file__,
        native_binary=str(native_file),
        native_sha256=hashlib.sha256(native_file.read_bytes()).hexdigest(),
        source_commit=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=Path(__file__).parents[2], text=True
        ).strip(),
        source_dirty=bool(
            subprocess.check_output(
                ["git", "status", "--porcelain"], cwd=Path(__file__).parents[2], text=True
            ).strip()
        ),
        thread_environment={
            name: os.environ.get(name)
            for name in ["RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"]
        },
        parity=comparison,
    )
    actual = benchmark.pedantic(
        python_run if implementation == "archive-python" else rust_run,
        rounds=5,
        iterations=1,
        warmup_rounds=1,
    )
    comparison = compare_frames(expected, actual)
    _assert_archive_parity(expected, actual, comparison, label)
