"""Regression tests for packaging, container, documentation, and release hygiene."""

from __future__ import annotations

import importlib.util
import re
import shutil
import subprocess
from pathlib import Path

import pytest
from typer.testing import CliRunner

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    import tomli as tomllib  # type: ignore[no-redef]

from mapping import filter_remap_reads, run_mapping
from mapping.__main__ import app as map_app

ROOT = Path(__file__).resolve().parents[1]
RUNNER = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})


def _plain(text: str) -> str:
    return re.sub(r"\x1b\[[0-9;]*m", "", text)


def _load_conf_module():
    conf_path = ROOT / "docs" / "source" / "conf.py"
    spec = importlib.util.spec_from_file_location("wasp2_sphinx_conf", conf_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_citation_cff_valid_schema_and_no_entity_affiliation() -> None:
    text = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    cargo = tomllib.loads((ROOT / "rust" / "Cargo.toml").read_text(encoding="utf-8"))

    assert re.search(r"^cff-version:\s*1\.2\.0\s*$", text, re.MULTILINE)
    assert re.search(
        rf'^version:\s*"{re.escape(cargo["package"]["version"])}"\s*$', text, re.MULTILINE
    )
    date_match = re.search(r'^date-released:\s*"([^"]+)"\s*$', text, re.MULTILINE)
    if date_match is not None:
        release_date = date_match.group(1)
        assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", release_date), release_date
        changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
        assert (
            re.search(
                rf"^## \[{re.escape(cargo['package']['version'])}\] - {re.escape(release_date)}\s*$",
                changelog,
                re.MULTILINE,
            )
            is not None
        ), "CITATION.cff date-released must match CHANGELOG.md release heading"

    # Parse authors block to ensure no entity author (`- name:`) carries illegal `affiliation:`
    authors_match = re.search(r"^authors:\s*\n((?:[ \t]+.*\n|#.*\n|\s*\n)*)", text, re.MULTILINE)
    assert authors_match is not None
    entries = re.split(r"(?m)^  - ", authors_match.group(1))
    entity_entries = [entry for entry in entries if entry.startswith("name:")]
    assert entity_entries, "expected institutional author entry"
    for entity in entity_entries:
        assert not re.search(r"^\s*affiliation:", entity, re.MULTILINE), (
            "CFF 1.2.0 forbids affiliation on entity authors"
        )

    assert 'doi: "10.1038/nmeth.3582"' in text


def test_readme_pypi_links_and_citation() -> None:
    readme = (ROOT / "README.md").read_text(encoding="utf-8")

    # No relative markdown links that break on PyPI
    assert "(docs/CONTAINER_USAGE.md)" not in readme
    assert "(CITATION.cff)" not in readme
    assert "/blob/dev/" not in readme

    assert "https://github.com/mcvickerlab/WASP2/blob/master/docs/CONTAINER_USAGE.md" in readme
    assert (
        "https://mcvickerlab.github.io/WASP2/installation.html#development-installation" in readme
    )
    assert "https://mcvickerlab.github.io/WASP2/changelog.html" in readme
    assert "## Citation" in readme
    assert "https://github.com/mcvickerlab/WASP2/blob/master/CITATION.cff" in readme
    assert "10.1038/nmeth.3582" in readme


def test_changelog_migration_table_and_entries() -> None:
    changelog = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
    unreleased = changelog.split("## [1.4.1]", 1)[0]

    assert "### Upgrading from v1.4.x to v1.5.0" in unreleased
    for needle in (
        "0x904",
        "focal-patch-v2",
        ".alt",
        "--variants joint",
        "Contig naming mismatches",
        "--include-multiallelic",
        "--no-rust",
        "research-linear",
        "--phased",
        "obs=cells",
        "#176",
        "#177",
        "#178",
        "#179",
        "#180",
        "#181",
        "#182",
    ):
        assert needle in unreleased, f"Missing {needle!r} in Unreleased CHANGELOG"

    # Ensure the old ambiguous line-30 phrasing is fixed
    assert "(`--include-multiallelic` opts in to multi-allelic sites)" not in unreleased
    assert "reject `--include-multiallelic` with exit code 2" in unreleased


def test_docs_quickstart_faq_workflows_and_platform_notes() -> None:
    index_rst = (ROOT / "docs/source/index.rst").read_text(encoding="utf-8")
    for needle in (
        "wasp2-map make-reads",
        "wasp2-map filter-remapped",
        "wasp2-count count-variants",
        "wasp2-analyze find-imbalance",
        "Citation",
        "CITATION.cff",
        "10.1038/nmeth.3582",
    ):
        assert needle in index_rst, needle

    faq_rst = (ROOT / "docs/source/faq.rst").read_text(encoding="utf-8")
    for needle in ("count-cohort", "--scope per-donor", "find-imbalance-sc", "compare-imbalance"):
        assert needle in faq_rst, needle

    choosing_rst = (ROOT / "docs/source/choosing_workflow.rst").read_text(encoding="utf-8")
    assert "https://github.com/mcvickerlab/WASP2/tree/master/pipelines" in choosing_rst
    for pipe in ("nf-rnaseq", "nf-atacseq", "nf-scatac", "nf-outrider"):
        assert f"https://github.com/mcvickerlab/WASP2/tree/master/pipelines/{pipe}" in choosing_rst

    for guide in ("docs/source/user_guide/counting.rst", "docs/source/user_guide/mapping.rst"):
        text = (ROOT / guide).read_text(encoding="utf-8")
        assert "--no-rust" in text
        assert "exit code **2**" in text

    install_rst = (ROOT / "docs/source/installation.rst").read_text(encoding="utf-8")
    assert "https://github.com/mcvickerlab/WASP2/blob/master/docs/CONTAINER_USAGE.md" in install_rst
    assert "llvm@19" in install_rst and "LIBCLANG_PATH" in install_rst
    assert "3.11 and 3.12" in install_rst

    container_md = (ROOT / "docs/CONTAINER_USAGE.md").read_text(encoding="utf-8")
    assert "Colima" in container_md and "Linux-only" in container_md
    assert "non-AVX2" in container_md and "polars-lts-cpu" in container_md
    assert "`linux/amd64` only" in container_md


def test_pyproject_maturin_sdist_and_metadata_hygiene() -> None:
    data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    project = data["project"]

    assert project["license-files"] == [
        "LICENSE",
        "rust/licenses/SCIPY-LICENSE.txt",
        "rust/licenses/NUMPY-LICENSE.txt",
    ]
    assert project["urls"]["Changelog"] == "https://mcvickerlab.github.io/WASP2/changelog.html"

    assert "maturin>=1.9,<2.0" in data["build-system"]["requires"]
    extras = project["optional-dependencies"]
    assert "maturin>=1.9,<2.0" in extras["dev"]
    assert "maturin>=1.9,<2.0" in extras["rust"]

    includes = data["tool"]["maturin"]["include"]
    assert includes, "expected sdist include entries"
    for entry in includes:
        assert isinstance(entry, dict), f"bare include pollutes site-packages: {entry!r}"
        assert entry.get("format") == "sdist", f"non-sdist include pollutes wheel: {entry!r}"


def test_singularity_ignore_pixi_and_legacy_cpu_docs() -> None:
    singularity = (ROOT / "Singularity.def").read_text(encoding="utf-8")
    assert ":latest" not in singularity
    assert "count-cohort" in singularity
    assert "--samples sample1" in singularity
    assert "export LC_ALL=C.UTF-8" in singularity
    assert 'PATH="/usr/local/bin:$PATH"' not in singularity
    assert "org.opencontainers.image.licenses MIT" in singularity

    gitignore = (ROOT / ".gitignore").read_text(encoding="utf-8")
    assert ".pixi/" in gitignore and "pixi.lock" in gitignore

    dockerignore = (ROOT / ".dockerignore").read_text(encoding="utf-8")
    assert ".pixi" in dockerignore and "pixi.lock" in dockerignore

    pixi = tomllib.loads((ROOT / "pixi.toml").read_text(encoding="utf-8"))
    assert "wasp2.__version__" in pixi["tasks"]["verify"]
    assert "research_linear_enabled() is True" in pixi["tasks"]["verify"]
    assert "scripts/" in pixi["feature"]["dev"]["tasks"]["lint"]
    assert "--ignore=tests/sanity" in pixi["feature"]["dev"]["tasks"]["test"]

    for rel in ("scripts/check_cpu_and_polars_compat.py", "CONTRIBUTING.md"):
        text = (ROOT / rel).read_text(encoding="utf-8")
        assert "pip uninstall -y polars" in text, rel
        assert "--force-reinstall --no-deps" in text, rel
        assert "polars-lts-cpu>=1.0.0,<2.0" in text, rel


def test_missing_samtools_preflight_in_mapping_api_and_cli(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    real_which = shutil.which

    def _no_samtools(cmd: str, *args, **kwargs):
        if cmd == "samtools":
            return None
        return real_which(cmd, *args, **kwargs)

    monkeypatch.setattr(shutil, "which", _no_samtools)

    # Direct preflight helper
    with pytest.raises(FileNotFoundError, match="mamba install -c bioconda samtools"):
        run_mapping._require_samtools()

    # run_wasp_filt fails fast before touching BAMs (while use_rust=False still raises ValueError first)
    with pytest.raises(FileNotFoundError, match="mamba install -c bioconda samtools"):
        run_mapping.run_wasp_filt(
            str(tmp_path / "remapped.bam"),
            to_remap_bam=str(tmp_path / "to_remap.bam"),
            keep_bam=str(tmp_path / "keep.bam"),
            wasp_out_bam=str(tmp_path / "out.bam"),
        )

    # CLI converts FileNotFoundError (OSError) to clean exit code 2
    res_filt = RUNNER.invoke(
        map_app,
        [
            "filter-remapped",
            str(tmp_path / "remapped.bam"),
            str(tmp_path / "to_remap.bam"),
            str(tmp_path / "keep.bam"),
            "-o",
            str(tmp_path / "out.bam"),
        ],
    )
    assert res_filt.exit_code == 2, (res_filt.output, res_filt.exception)
    normalized = " ".join(_plain(res_filt.output).replace("│", " ").split())
    assert "mamba install -c bioconda samtools" in normalized

    # Direct merge_filt_bam also translates FileNotFoundError cleanly without breaking subprocess mocks
    def _missing_exe(*_args, **_kwargs):
        raise FileNotFoundError(2, "No such file or directory", "samtools")

    monkeypatch.setattr(filter_remap_reads.subprocess, "run", _missing_exe)
    with pytest.raises(FileNotFoundError, match="mamba install -c bioconda samtools"):
        filter_remap_reads.merge_filt_bam("k.bam", "r.bam", "o.bam")


def test_docs_workflow_prevents_untagged_master_deploy_and_conf_banner(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    docs_yml = (ROOT / ".github/workflows/docs.yml").read_text(encoding="utf-8")
    deploy = docs_yml.split("\n  deploy:\n", 1)[1]

    # Build still runs on push to master/dev for release_gate.py, but never deploys on raw tag push
    assert "branches: [master, dev]" in docs_yml
    assert not re.search(r"(?m)^\s*tags:", docs_yml)
    assert "fetch-tags: true" in docs_yml
    # Deploy triggers only via release.yml publication-gate call, published GitHub Release, or manual master dispatch
    assert "inputs.deploy" in deploy
    assert "github.event_name == 'release'" in deploy
    assert "startsWith(github.ref, 'refs/tags/v')" not in deploy
    assert "!inputs.source_ref" in deploy
    assert (
        "github.ref == 'refs/heads/master' && !inputs.source_ref && (github.event_name == 'push'"
        not in deploy
    )

    conf = _load_conf_module()

    # Untagged repo -> pre-release banner
    monkeypatch.setattr(conf.subprocess, "check_output", lambda *a, **k: "")
    assert conf._resolve_docs_announcement("1.5.0", tmp_path) == (
        "WASP2 v1.5.0 (pre-release / unreleased)"
    )

    # Missing .git / subprocess error -> graceful fallback to pre-release banner
    def _no_git(*_a, **_k):
        raise subprocess.CalledProcessError(128, ["git", "tag"])

    monkeypatch.setattr(conf.subprocess, "check_output", _no_git)
    assert conf._resolve_docs_announcement("1.5.0", tmp_path) == (
        "WASP2 v1.5.0 (pre-release / unreleased)"
    )

    # Tagged repo -> stable release banner
    monkeypatch.setattr(conf.subprocess, "check_output", lambda *a, **k: "v1.5.0\n")
    assert conf._resolve_docs_announcement("1.5.0", tmp_path) == "WASP2 v1.5.0 documentation"
