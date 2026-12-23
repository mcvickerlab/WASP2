"""Regression tests for dependency security remediation and optional tutorials extra."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse
from typer.testing import CliRunner

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    import tomli as tomllib  # type: ignore[no-redef]


ROOT = Path(__file__).resolve().parents[1]
RUNNER = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})


def test_core_dependencies_preserve_anndata_and_move_scanpy_to_tutorials() -> None:
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    core = data["project"]["dependencies"]
    extras = data["project"]["optional-dependencies"]

    assert any(dep.startswith("anndata") for dep in core), "anndata must stay in core dependencies"
    assert not any(dep.startswith("scanpy") for dep in core), (
        "scanpy is unused in src/ and must not be in core dependencies"
    )
    assert "tutorials" in extras, "expected [tutorials] optional dependency extra"
    assert any(dep.startswith("scanpy") for dep in extras["tutorials"])


def test_docutils_patch_constraint_and_python313_docs_configuration() -> None:
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    docs_extra = data["project"]["optional-dependencies"]["docs"]
    assert any(
        "docutils>=0.23.1" in dep and "python_version >= '3.13'" in dep for dep in docs_extra
    ), docs_extra

    req_txt = (ROOT / "docs" / "requirements.txt").read_text(encoding="utf-8")
    assert 'docutils>=0.23.1; python_version >= "3.13"' in req_txt

    docs_yml = (ROOT / ".github" / "workflows" / "docs.yml").read_text(encoding="utf-8")
    assert 'python-version: "3.13"' in docs_yml

    rtd_yml = (ROOT / ".readthedocs.yaml").read_text(encoding="utf-8")
    assert 'python: "3.13"' in rtd_yml


def test_security_workflow_preserves_strict_policy_and_tracks_optional_extras() -> None:
    sec_yml = (ROOT / ".github" / "workflows" / "security.yml").read_text(encoding="utf-8")

    # Never weaken pip-audit policy with vulnerability exceptions
    assert "--ignore-vuln" not in sec_yml
    assert 'python-version: "3.13"' in sec_yml

    # Core audit resolves across all supported Python versions
    for pyver in ("3.10", "3.11", "3.12", "3.13"):
        assert pyver in sec_yml

    # Optional tutorial & benchmark extras are explicitly audited in a separate job
    assert "python-optional:" in sec_yml
    assert "--extra tutorials" in sec_yml
    assert "--extra benchmark" in sec_yml


def test_single_cell_modules_and_cli_work_without_scanpy(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Confirm single-cell counting/analysis have zero runtime dependency on scanpy."""
    # Block scanpy imports completely (simulating an environment without scanpy installed)
    monkeypatch.setitem(sys.modules, "scanpy", None)
    for key in list(sys.modules):
        if key.startswith("scanpy."):
            monkeypatch.setitem(sys.modules, key, None)

    with pytest.raises(ModuleNotFoundError):
        importlib.import_module("scanpy")

    # Core single-cell modules import cleanly without scanpy
    import analysis.as_analysis_sc as as_analysis_sc
    import analysis.compare_ai as compare_ai
    import counting.count_alleles_sc as count_alleles_sc
    from analysis.__main__ import app as analyze_app

    assert callable(count_alleles_sc.make_count_matrix)
    assert callable(as_analysis_sc.get_imbalance_sc)
    assert callable(compare_ai.get_compared_imbalance)

    # Build a synthetic single-cell AnnData (.h5ad) and run find-imbalance-sc + compare-imbalance
    n_cells_per_group = 6
    n_cells = n_cells_per_group * 2
    n_snps = 2
    ref_mat = sparse.csr_matrix(
        np.vstack(
            [
                np.tile([15, 14], (n_cells_per_group, 1)),
                np.tile([3, 4], (n_cells_per_group, 1)),
            ]
        ),
        dtype=np.int32,
    )
    alt_mat = sparse.csr_matrix(
        np.vstack(
            [
                np.tile([2, 3], (n_cells_per_group, 1)),
                np.tile([16, 15], (n_cells_per_group, 1)),
            ]
        ),
        dtype=np.int32,
    )
    obs = pd.DataFrame(index=[f"cell_{i}" for i in range(n_cells)])
    var = pd.DataFrame(
        {
            "index": [0, 1],
            "chrom": ["chr1", "chr1"],
            "pos": [101, 151],
            "ref": ["A", "C"],
            "alt": ["G", "T"],
            "GT": ["0|1", "0|1"],
        },
        index=["chr1:101:A:G", "chr1:151:C:T"],
    )
    adata = ad.AnnData(
        X=ref_mat + alt_mat,
        obs=obs,
        var=var,
        layers={"ref": ref_mat, "alt": alt_mat},
        uns={"feature": pd.DataFrame({"index": [0, 1], "region": ["peak1", "peak1"]})},
    )
    h5ad_path = tmp_path / "sc_counts.h5ad"
    adata.write_h5ad(h5ad_path)

    bc_map = tmp_path / "bc_map.tsv"
    bc_map.write_text(
        "\n".join(
            [f"cell_{i}\tGroupA" for i in range(n_cells_per_group)]
            + [f"cell_{i}\tGroupB" for i in range(n_cells_per_group, n_cells)]
        )
        + "\n",
        encoding="utf-8",
    )

    out_dir = tmp_path / "sc_out"
    out_dir.mkdir()
    res_sc = RUNNER.invoke(
        analyze_app,
        [
            "find-imbalance-sc",
            str(h5ad_path),
            str(bc_map),
            "--min",
            "5",
            "--out_file",
            str(out_dir / "ai.tsv"),
        ],
    )
    assert res_sc.exit_code == 0, (res_sc.output, res_sc.exception)
    assert (out_dir / "ai_GroupA.tsv").exists()
    assert (out_dir / "ai_GroupB.tsv").exists()

    cmp_out = tmp_path / "cmp.tsv"
    res_cmp = RUNNER.invoke(
        analyze_app,
        [
            "compare-imbalance",
            str(h5ad_path),
            str(bc_map),
            "--min",
            "5",
            "--out_file",
            str(cmp_out),
        ],
    )
    assert res_cmp.exit_code == 0, (res_cmp.output, res_cmp.exception)
    cmp_files = sorted(tmp_path.glob("cmp_*.tsv"))
    assert len(cmp_files) == 1, cmp_files
    cmp_df = pd.read_csv(cmp_files[0], sep="\t")
    assert len(cmp_df) == 1
    assert np.isfinite(cmp_df["pval"].iloc[0])
