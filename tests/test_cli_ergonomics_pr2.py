"""Regression tests for PR Candidate 2: CLI validation ergonomics, exit codes, and docs."""

from __future__ import annotations

import re
import shutil
from pathlib import Path

import pandas as pd
import polars as pl
import pysam
import pytest
from typer.testing import CliRunner

from analysis import run_analysis as run_analysis_mod
from analysis.__main__ import app as analyze_app
from counting import count_alleles
from counting import filter_variant_data as fvd
from counting.__main__ import app as count_app
from counting.run_counting_cohort import run_count_cohort
from mapping import run_mapping
from mapping.__main__ import app as map_app
from wasp2 import combinatorics_indels as comb

REPO_ROOT = Path(__file__).resolve().parents[1]
RUNNER = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})


def _plain(text: str) -> str:
    return re.sub(r"\x1b\[[0-9;]*m", "", text)


def _make_indexed_bam(
    path: Path, *, chrom: str = "chr1", with_index: bool = True, cb: str | None = None
) -> Path:
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": 5000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        rec = pysam.AlignedSegment(bam.header)
        rec.query_name = "read1"
        rec.flag = 0
        rec.reference_id = 0
        rec.reference_start = 90
        rec.mapping_quality = 60
        rec.cigarstring = "30M"
        rec.query_sequence = "A" * 30
        rec.query_qualities = pysam.qualitystring_to_array("I" * 30)
        if cb is not None:
            rec.set_tag("CB", cb)
        bam.write(rec)
    if with_index:
        pysam.index(str(path))
    return path


def _make_vcf_gz(
    path: Path, *, chrom: str = "chr1", pos: int = 100, with_index: bool = True
) -> Path:
    raw = path.with_suffix("") if path.suffix == ".gz" else path
    raw.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={chrom},length=5000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"{chrom}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )
    if path.suffix == ".gz":
        pysam.tabix_compress(str(raw), str(path), force=True)
        raw.unlink()
        if with_index:
            pysam.tabix_index(str(path), preset="vcf", force=True)
    return path


# ---------------------------------------------------------------------------
# DEF-01: find-imbalance clean rc=2 validation errors
# ---------------------------------------------------------------------------


def test_def01_empty_0byte_count_tsv_rc2(tmp_path: Path) -> None:
    empty = tmp_path / "empty.tsv"
    empty.write_text("", encoding="utf-8")
    out = tmp_path / "out.tsv"

    with pytest.raises(ValueError, match="empty"):
        run_analysis_mod.WaspAnalysisData(empty)

    res = RUNNER.invoke(analyze_app, ["find-imbalance", str(empty), "-o", str(out)])
    assert res.exit_code == 2, (res.output, res.exception)
    assert "empty" in _plain(res.output).lower()
    assert not out.exists()


def test_def01_missing_count_file_rc2(tmp_path: Path) -> None:
    missing = tmp_path / "does_not_exist.tsv"
    res = RUNNER.invoke(
        analyze_app, ["find-imbalance", str(missing), "-o", str(tmp_path / "out.tsv")]
    )
    assert res.exit_code == 2, (res.output, res.exception)


def test_def01_malformed_sidecar_missing_columns_rc2(tmp_path: Path) -> None:
    counts = tmp_path / "counts.tsv"
    counts.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\nchr1\t100\tAT\tA\t15\t15\n",
        encoding="utf-8",
    )
    bad_sidecar = tmp_path / "bad_sidecar.tsv"
    bad_sidecar.write_text("eta_capture_offset\n1.1\n", encoding="utf-8")

    with pytest.raises(ValueError, match="chrom"):
        run_analysis_mod._load_capture_offset_rows(counts, "sidecar", str(bad_sidecar), None)

    out = tmp_path / "out.tsv"
    res = RUNNER.invoke(
        analyze_app,
        [
            "find-imbalance",
            str(counts),
            "--capture-offset-mode",
            "sidecar",
            "--capture-offset-file",
            str(bad_sidecar),
            "-o",
            str(out),
        ],
    )
    assert res.exit_code == 2, (res.output, res.exception)
    plain = _plain(res.output)
    assert "chrom" in plain and "pos" in plain
    assert not out.exists()


def test_def01_missing_sidecar_file_rc2(tmp_path: Path) -> None:
    counts = tmp_path / "counts.tsv"
    counts.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\nchr1\t100\tAT\tA\t15\t15\n",
        encoding="utf-8",
    )
    res = RUNNER.invoke(
        analyze_app,
        [
            "find-imbalance",
            str(counts),
            "--capture-offset-mode",
            "sidecar",
            "--capture-offset-file",
            str(tmp_path / "no_such_sidecar.tsv"),
            "-o",
            str(tmp_path / "out.tsv"),
        ],
    )
    assert res.exit_code == 2, (res.output, res.exception)


@pytest.mark.parametrize(
    "tsv_text,extra_args,expected_fragment",
    [
        (
            "chrom\tpos\tref\talt\talt_count\nchr1\t10\tA\tG\t15\n",
            [],
            "ref_count",
        ),
        (
            "chrom\tpos\tref\talt\tref_count\talt_count\nchr1\t10\tA\tG\t15\t15\n",
            ["--region-col", "no_such_col"],
            "no_such_col",
        ),
        (
            "chrom\tpos\tref\talt\tref_count\talt_count\nchr1\t10\tA\tG\tabc\t15\n",
            [],
            "Invalid ref_count",
        ),
        (
            "chrom\tpos\tref\talt\tref_count\tref_count\talt_count\nchr1\t10\tA\tG\t15\t15\t15\n",
            [],
            "duplicate",
        ),
    ],
)
def test_def01_rust_user_data_runtime_errors_rc2(
    tmp_path: Path, tsv_text: str, extra_args: list[str], expected_fragment: str
) -> None:
    counts = tmp_path / "bad.tsv"
    counts.write_text(tsv_text, encoding="utf-8")
    out = tmp_path / "out.tsv"
    res = RUNNER.invoke(analyze_app, ["find-imbalance", str(counts), *extra_args, "-o", str(out)])
    assert res.exit_code == 2, (res.output, res.exception)
    assert expected_fragment.lower() in _plain(res.output).lower()
    assert not out.exists()


@pytest.mark.parametrize(
    "tsv_text,extra_args",
    [
        (
            "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\n"
            "chr1\t1\tA\tG\t0|1\tr1\t20\t0\n"
            "chr1\t2\tA\tG\t0|1\tr2\t10\t10\n",
            ["--pseudocount", "0", "--numeric-policy", "centered", "--region-col", "region"],
        ),
        (
            "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\n"
            "chr1\t1\tA\tG\t0|1\tr1\t40000\t40000\n",
            ["--numeric-policy", "centered", "--region-col", "region"],
        ),
    ],
)
def test_def01_explicit_centered_policy_runtime_errors_rc2(
    tmp_path: Path, tsv_text: str, extra_args: list[str]
) -> None:
    counts = tmp_path / "counts.tsv"
    counts.write_text(tsv_text, encoding="utf-8")
    out = tmp_path / "out.tsv"
    res = RUNNER.invoke(analyze_app, ["find-imbalance", str(counts), *extra_args, "-o", str(out)])
    assert res.exit_code == 2, (res.output, res.exception)
    assert "--numeric-policy" in _plain(res.output)
    assert not out.exists()


def test_def01_per_donor_validation_errors_rc2(tmp_path: Path) -> None:
    counts = tmp_path / "no_donor.tsv"
    counts.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\nchr1\t10\tA\tG\t15\t15\n",
        encoding="utf-8",
    )
    res = RUNNER.invoke(
        analyze_app,
        [
            "find-imbalance",
            str(counts),
            "--scope",
            "per-donor",
            "--unit",
            "snv",
            "-o",
            str(tmp_path / "out.tsv"),
        ],
    )
    assert res.exit_code == 2, (res.output, res.exception)
    assert "donor_id" in _plain(res.output)


@pytest.mark.parametrize(
    "msg",
    [
        "Rust analysis extension not available. Build it with `maturin develop --release`.",
        "Rust donor-analysis API is not available",
        "Input changed while it was being hashed: /tmp/x",
        "Rust returned an invalid rho",
        "Rust donor run for d1 omitted n_observations",
        "Internal error: unexpected invariant violation",
    ],
)
def test_def01_internal_runtime_errors_not_masked(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, msg: str
) -> None:
    import analysis.__main__ as analysis_cli

    def _boom(**_kwargs):
        raise RuntimeError(msg)

    monkeypatch.setattr(analysis_cli, "run_ai_analysis", _boom)
    res = RUNNER.invoke(analyze_app, ["find-imbalance", str(tmp_path / "any.tsv")])
    assert res.exit_code == 1
    assert isinstance(res.exception, RuntimeError)
    assert msg in str(res.exception)


# ---------------------------------------------------------------------------
# DEF-02: count-cohort, empty BED/GTF/0-overlap, missing bedtools, missing .bai/pgenlib
# ---------------------------------------------------------------------------


def test_def02_count_cohort_existing_outdir_rc2_and_api_fileexistserror(tmp_path: Path) -> None:
    bam = _make_indexed_bam(tmp_path / "d1.bam")
    vcf = _make_vcf_gz(tmp_path / "cohort.vcf.gz")
    manifest = tmp_path / "donors.tsv"
    manifest.write_text(f"donor_id\tvcf_sample\tbam\nD1\tS1\t{bam}\n", encoding="utf-8")
    existing = tmp_path / "existing_dir"
    existing.mkdir()

    # Python API contract preserved: raises FileExistsError directly
    with pytest.raises(FileExistsError):
        run_count_cohort(str(manifest), str(vcf), str(existing), unit="snv")

    # CLI exits rc=2 cleanly
    res = RUNNER.invoke(
        count_app,
        ["count-cohort", str(manifest), str(vcf), str(existing), "--unit", "snv"],
    )
    assert res.exit_code == 2, (res.output, res.exception)

    # Missing manifest also exits rc=2
    res_missing = RUNNER.invoke(
        count_app,
        [
            "count-cohort",
            str(tmp_path / "missing.tsv"),
            str(vcf),
            str(tmp_path / "out2"),
            "--unit",
            "snv",
        ],
    )
    assert res_missing.exit_code == 2, (res_missing.output, res_missing.exception)


def test_def02_empty_bed_zero_overlap_and_empty_gtf_rc2(tmp_path: Path) -> None:
    bam = _make_indexed_bam(tmp_path / "s1.bam")
    vcf = _make_vcf_gz(tmp_path / "v.vcf.gz")

    # 1. 0-byte BED
    empty_bed = tmp_path / "empty.bed"
    empty_bed.write_text("", encoding="utf-8")
    res_empty_bed = RUNNER.invoke(
        count_app,
        [
            "count-variants",
            str(bam),
            str(vcf),
            "-s",
            "S1",
            "--region",
            str(empty_bed),
            "-o",
            str(tmp_path / "o1.tsv"),
        ],
    )
    assert res_empty_bed.exit_code == 2, (res_empty_bed.output, res_empty_bed.exception)
    assert "empty" in _plain(res_empty_bed.output).lower()

    # 2. Non-overlapping BED (0-overlap intersection)
    disjoint_bed = tmp_path / "disjoint.bed"
    disjoint_bed.write_text("chr1\t2000\t2500\tpeak_far\n", encoding="utf-8")
    res_zero = RUNNER.invoke(
        count_app,
        [
            "count-variants",
            str(bam),
            str(vcf),
            "-s",
            "S1",
            "--region",
            str(disjoint_bed),
            "-o",
            str(tmp_path / "o2.tsv"),
        ],
    )
    assert res_zero.exit_code == 2, (res_zero.output, res_zero.exception)
    assert "no variants overlapped" in _plain(res_zero.output).lower()

    # 3. 0-byte GTF
    empty_gtf = tmp_path / "empty.gtf"
    empty_gtf.write_text("", encoding="utf-8")
    res_gtf = RUNNER.invoke(
        count_app,
        [
            "count-variants",
            str(bam),
            str(vcf),
            "-s",
            "S1",
            "--region",
            str(empty_gtf),
            "-o",
            str(tmp_path / "o3.tsv"),
        ],
    )
    assert res_gtf.exit_code == 2, (res_gtf.output, res_gtf.exception)
    assert "empty" in _plain(res_gtf.output).lower()


def test_def02_missing_bedtools_clean_rc2(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    bam = _make_indexed_bam(tmp_path / "s1.bam", cb="ACGT-1")
    vcf = _make_vcf_gz(tmp_path / "v.vcf.gz")
    reg = tmp_path / "peaks.bed"
    reg.write_text("chr1\t50\t200\tp1\n", encoding="utf-8")
    bc = tmp_path / "barcodes.txt"
    bc.write_text("ACGT-1\n", encoding="utf-8")

    real_which = shutil.which

    def _no_bedtools(cmd: str, *args, **kwargs):
        if cmd == "bedtools":
            return None
        return real_which(cmd, *args, **kwargs)

    monkeypatch.setattr(shutil, "which", _no_bedtools)

    # Direct helper check (filter_variant_data)
    with pytest.raises(FileNotFoundError, match="mamba install -c bioconda bedtools"):
        fvd.intersect_vcf_region(reg, reg, tmp_path / "x.bed")

    # Direct helper check (combinatorics_indels)
    with pytest.raises(FileNotFoundError, match="mamba install -c bioconda bedtools"):
        comb._map_variants_to_bed_regions(
            [{"chrom": "chr1", "pos1": 100, "ref": "A", "alt": "G"}],
            str(reg),
            use_region_names=False,
        )

    # Bulk CLI rc=2
    res_bulk = RUNNER.invoke(
        count_app,
        [
            "count-variants",
            str(bam),
            str(vcf),
            "-s",
            "S1",
            "--region",
            str(reg),
            "-o",
            str(tmp_path / "o.tsv"),
        ],
    )
    assert res_bulk.exit_code == 2, (res_bulk.output, res_bulk.exception)
    assert "bedtools" in _plain(res_bulk.output).lower()

    # SC CLI rc=2
    res_sc = RUNNER.invoke(
        count_app,
        [
            "count-variants-sc",
            str(bam),
            str(vcf),
            str(bc),
            "-s",
            "S1",
            "--feature",
            str(reg),
            "-o",
            str(tmp_path / "o.h5ad"),
        ],
    )
    assert res_sc.exit_code == 2, (res_sc.output, res_sc.exception)
    assert "bedtools" in _plain(res_sc.output).lower()


def test_def02_missing_bai_and_pgenlib_rc2(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    unindexed_bam = _make_indexed_bam(tmp_path / "no_bai.bam", with_index=False, cb="ACGT-1")
    vcf = _make_vcf_gz(tmp_path / "v.vcf.gz")
    bc = tmp_path / "barcodes.txt"
    bc.write_text("ACGT-1\n", encoding="utf-8")

    # Missing .bai -> bulk count-variants SNV rc=2
    res_bulk = RUNNER.invoke(
        count_app,
        [
            "count-variants",
            str(unindexed_bam),
            str(vcf),
            "-s",
            "S1",
            "-o",
            str(tmp_path / "o1.tsv"),
        ],
    )
    assert res_bulk.exit_code == 2, (res_bulk.output, res_bulk.exception)

    # Missing .bai -> SC count-variants-sc SNV rc=2
    res_sc = RUNNER.invoke(
        count_app,
        [
            "count-variants-sc",
            str(unindexed_bam),
            str(vcf),
            str(bc),
            "-s",
            "S1",
            "-o",
            str(tmp_path / "o2.h5ad"),
        ],
    )
    assert res_sc.exit_code == 2, (res_sc.output, res_sc.exception)

    # Missing BAM / OSError on filter-remapped SNV -> rc=2
    res_filt = RUNNER.invoke(
        map_app,
        [
            "filter-remapped",
            str(tmp_path / "missing_remapped.bam"),
            str(tmp_path / "missing_to_remap.bam"),
            str(tmp_path / "missing_keep.bam"),
            "-o",
            str(tmp_path / "out_filt.bam"),
        ],
    )
    assert res_filt.exit_code == 2, (res_filt.output, res_filt.exception)

    # Missing pgenlib ImportError -> rc=2 on count-variants, count-variants-sc, make-reads
    import counting.__main__ as count_cli
    import counting.run_counting_sc as count_sc_mod
    import mapping.__main__ as map_cli

    def _pgen_err(*_args, **_kwargs):
        raise ImportError("pgenlib is required for PGEN support. Install with: pip install pgenlib")

    monkeypatch.setattr(count_cli, "run_count_variants", _pgen_err)
    res_pg_bulk = RUNNER.invoke(count_app, ["count-variants", str(unindexed_bam), "x.pgen"])
    assert res_pg_bulk.exit_code == 2, (res_pg_bulk.output, res_pg_bulk.exception)
    assert "pgenlib" in _plain(res_pg_bulk.output)

    monkeypatch.setattr(count_sc_mod, "run_count_variants_sc", _pgen_err)
    res_pg_sc = RUNNER.invoke(
        count_app, ["count-variants-sc", str(unindexed_bam), "x.pgen", str(bc)]
    )
    assert res_pg_sc.exit_code == 2, (res_pg_sc.output, res_pg_sc.exception)
    assert "pgenlib" in _plain(res_pg_sc.output)

    monkeypatch.setattr(map_cli, "run_make_remap_reads", _pgen_err)
    res_pg_map = RUNNER.invoke(map_app, ["make-reads", str(unindexed_bam), "x.pgen", "-s", "S1"])
    assert res_pg_map.exit_code == 2, (res_pg_map.output, res_pg_map.exception)
    assert "pgenlib" in _plain(res_pg_map.output)


# ---------------------------------------------------------------------------
# DEF-05b/c/d: help text accuracy & float z_cutoff + --zscore_boundary
# ---------------------------------------------------------------------------


def test_def05b_indel_constructor_help_says_verify_not_override() -> None:
    res = RUNNER.invoke(map_app, ["filter-remapped", "--help"], terminal_width=240)
    assert res.exit_code == 0
    plain = _plain(res.output)
    assert "Check or override" not in plain
    assert "Verify that the indel reconstruction method matches" in plain


def test_def05c_capture_offset_file_help_says_tsv_not_json() -> None:
    res = RUNNER.invoke(analyze_app, ["find-imbalance", "--help"], terminal_width=240)
    assert res.exit_code == 0
    plain = _plain(res.output)
    assert "TSV/JSON" not in plain
    assert "Sidecar TSV supplying" in plain


@pytest.mark.parametrize("flag", ["--z_cutoff", "--zscore_boundary", "--zcore_boundary"])
def test_def05d_sc_z_cutoff_accepts_float_and_zscore_boundary(
    monkeypatch: pytest.MonkeyPatch, flag: str
) -> None:
    import analysis.run_analysis_sc as sc_mod
    import analysis.run_compare_ai as cmp_mod

    seen_sc: dict = {}
    seen_cmp: dict = {}

    monkeypatch.setattr(sc_mod, "run_ai_analysis_sc", lambda **kw: seen_sc.update(kw))
    monkeypatch.setattr(cmp_mod, "run_ai_comparison", lambda **kw: seen_cmp.update(kw))

    res_sc = RUNNER.invoke(analyze_app, ["find-imbalance-sc", "a.h5ad", "bc.tsv", flag, "2.5"])
    assert res_sc.exit_code == 0, (res_sc.output, res_sc.exception)
    assert seen_sc["z_cutoff"] == pytest.approx(2.5)
    assert isinstance(seen_sc["z_cutoff"], float)

    res_cmp = RUNNER.invoke(analyze_app, ["compare-imbalance", "a.h5ad", "bc.tsv", flag, "2.5"])
    assert res_cmp.exit_code == 0, (res_cmp.output, res_cmp.exception)
    assert seen_cmp["z_cutoff"] == pytest.approx(2.5)
    assert isinstance(seen_cmp["z_cutoff"], float)


# ---------------------------------------------------------------------------
# DEF-08: legacy --no-rust rejection & zero-row find-imbalance TSV header
# ---------------------------------------------------------------------------


def test_def08_no_rust_rejected_rc2_cli_and_valueerror_api(tmp_path: Path) -> None:
    # count-variants --no-rust -> rc=2 immediately
    res_cnt = RUNNER.invoke(
        count_app, ["count-variants", "missing.bam", "missing.vcf.gz", "--no-rust"]
    )
    assert res_cnt.exit_code == 2, (res_cnt.output, res_cnt.exception)
    assert "--no-rust" in _plain(res_cnt.output)

    # count_alleles.make_count_df(use_rust=False) -> ValueError (not RuntimeError)
    df = pl.DataFrame(
        {
            "chrom": pl.Series(["chr1"], dtype=pl.Categorical),
            "pos": pl.Series([100], dtype=pl.UInt32),
            "ref": pl.Series(["A"], dtype=pl.Categorical),
            "alt": pl.Series(["G"], dtype=pl.Categorical),
        }
    )
    with pytest.raises(ValueError, match="no-rust|use_rust"):
        count_alleles.make_count_df("dummy.bam", df, use_rust=False)

    # filter-remapped --no-rust -> rc=2 immediately
    res_filt = RUNNER.invoke(
        map_app, ["filter-remapped", "missing.bam", "a.bam", "b.bam", "--no-rust"]
    )
    assert res_filt.exit_code == 2, (res_filt.output, res_filt.exception)
    assert "--no-rust" in _plain(res_filt.output)

    # run_mapping.run_wasp_filt(use_rust=False) -> ValueError
    with pytest.raises(ValueError, match="no-rust|use_rust"):
        run_mapping.run_wasp_filt(
            "missing.bam",
            to_remap_bam="a.bam",
            keep_bam="b.bam",
            wasp_out_bam=str(tmp_path / "out.bam"),
            use_rust=False,
        )


def test_def08_find_imbalance_zero_row_writes_headered_tsv(tmp_path: Path) -> None:
    counts = tmp_path / "low_depth.tsv"
    counts.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\nchr1\t100\tA\tG\t2\t2\n",
        encoding="utf-8",
    )

    # Standard mode (11 columns)
    out_std = tmp_path / "zero_std.tsv"
    res_std = RUNNER.invoke(
        analyze_app, ["find-imbalance", str(counts), "--min", "50", "-o", str(out_std)]
    )
    assert res_std.exit_code == 0, (res_std.output, res_std.exception)
    expected_11 = [
        "region",
        "ref_count",
        "alt_count",
        "N",
        "snp_count",
        "null_ll",
        "alt_ll",
        "mu",
        "lrt",
        "pval",
        "fdr_pval",
    ]
    df_pd = pd.read_csv(out_std, sep="\t")
    df_pl = pl.read_csv(out_std, separator="\t")
    assert list(df_pd.columns) == expected_11 and len(df_pd) == 0
    assert list(df_pl.columns) == expected_11 and df_pl.height == 0

    # Offset mode (15 columns)
    out_off = tmp_path / "zero_off.tsv"
    res_off = RUNNER.invoke(
        analyze_app,
        [
            "find-imbalance",
            str(counts),
            "--min",
            "50",
            "--capture-offset-mode",
            "fixed-eta",
            "--capture-offset-value",
            "1.1",
            "-o",
            str(out_off),
        ],
    )
    assert res_off.exit_code == 0, (res_off.output, res_off.exception)
    expected_15 = [*expected_11, "pval_marg", "fdr_pval_marg", "pval_sup", "fdr_pval_sup"]
    df_off_pd = pd.read_csv(out_off, sep="\t")
    df_off_pl = pl.read_csv(out_off, separator="\t")
    assert list(df_off_pd.columns) == expected_15 and len(df_off_pd) == 0
    assert list(df_off_pl.columns) == expected_15 and df_off_pl.height == 0


# ---------------------------------------------------------------------------
# DEF-06: help typos, phased-joint help note, and documentation contracts
# ---------------------------------------------------------------------------


def test_def06_help_typos_and_joint_phase_note() -> None:
    res_map = RUNNER.invoke(map_app, ["make-reads", "--help"], terminal_width=240)
    assert res_map.exit_code == 0
    plain_map = _plain(res_map.output)
    assert "files.Defaults" not in plain_map
    assert "files. Defaults" in plain_map
    assert "0|1" in plain_map and "1|0" in plain_map

    res_cnt = RUNNER.invoke(count_app, ["count-variants", "--help"], terminal_width=240)
    assert res_cnt.exit_code == 0
    plain_cnt = _plain(res_cnt.output)
    assert "countingDefaults" not in plain_cnt
    assert "counting. Defaults" in plain_cnt


def test_def06_docs_contracts() -> None:
    bulk_tut = (REPO_ROOT / "docs/source/tutorials/bulk_workflow.rst").read_text(encoding="utf-8")
    assert 'significant.to_csv("significant_ai.tsv", sep="\\t", index=False)' in bulk_tut
    assert "joint_ai_single.tsv" in bulk_tut

    sc_doc = (REPO_ROOT / "docs/source/user_guide/single_cell.rst").read_text(encoding="utf-8")
    assert "cat -A" not in sc_doc
    assert "cat -et" in sc_doc

    index_html = (REPO_ROOT / "docs/source/_static/index.html").read_text(encoding="utf-8")
    assert "wasp2.readthedocs.io" not in index_html
    assert "https://mcvickerlab.github.io/WASP2/" in index_html

    faq = (REPO_ROOT / "docs/source/faq.rst").read_text(encoding="utf-8")
    assert "NaN-propagation warning" not in faq

    # 3-step legacy-cpu install documented in all 4 locations
    for rel in (
        "docs/source/installation.rst",
        "README.md",
        "docs/source/faq.rst",
        "docs/source/development.rst",
    ):
        text = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert "pip uninstall -y polars" in text, rel
        assert "--force-reinstall --no-deps" in text, rel
        assert "polars-lts-cpu" in text, rel

    install_rst = (REPO_ROOT / "docs/source/installation.rst").read_text(encoding="utf-8")
    assert "source checkout" in install_rst.lower()

    # --model single default & --model linear limitations documented
    for rel in (
        "docs/source/user_guide/analysis.rst",
        "docs/source/choosing_workflow.rst",
        "docs/source/faq.rst",
    ):
        text = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert "--model single" in text and "--model linear" in text, rel
        assert (
            "overfit" in text.lower() or "constant-depth" in text.lower() or "small" in text.lower()
        ), rel

    # PR1 alignment: --variants joint phased het SNV requirement & --alt-file scope
    mapping_rst = (REPO_ROOT / "docs/source/user_guide/mapping.rst").read_text(encoding="utf-8")
    assert "check or override" not in mapping_rst.lower()
    assert "0|1" in mapping_rst and "1|0" in mapping_rst
    assert "indel" in mapping_rst and "joint" in mapping_rst

    analysis_rst = (REPO_ROOT / "docs/source/user_guide/analysis.rst").read_text(encoding="utf-8")
    assert "TSV/JSON" not in analysis_rst

    for rel in (
        "docs/source/user_guide/counting.rst",
        "docs/source/choosing_workflow.rst",
        "docs/source/faq.rst",
    ):
        text = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert "--variants joint" in text, rel
        assert "phased" in text.lower(), rel
