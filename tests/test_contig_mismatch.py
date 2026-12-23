"""Regression tests for DEF-03a: fail closed on zero contig overlap across mapping and counting."""

from __future__ import annotations

import json
import random
import re
from pathlib import Path

import polars as pl
import pysam
import pytest
from typer.testing import CliRunner

from counting import count_alleles, count_alleles_sc
from counting import run_counting_cohort as cohort_mod
from counting.__main__ import app as count_app
from mapping.__main__ import app as map_app
from mapping.run_mapping import run_make_remap_reads_unified
from wasp2.combinatorics_indels import (
    BAM_HEADER_PROVENANCE_PREFIX,
    SCHEMA_COMBINATORICS_BUNDLE_V1,
    sha256_file,
)
from wasp2.contigs import (
    ContigMismatchError,
    read_bam_contigs,
    validate_bam_contigs_against_bed,
    validate_bam_contigs_against_names,
    validate_contig_overlap,
)

CLI_RUNNER = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})


def _plain(result) -> str:
    return re.sub(r"\x1b\[[0-9;]*m", "", result.output)


def _write_fasta(path: Path, contigs: dict[str, str]) -> Path:
    with path.open("w", encoding="ascii") as fh:
        for name, seq in contigs.items():
            fh.write(f">{name}\n{seq}\n")
    pysam.faidx(str(path))
    return path


def _write_bam(
    path: Path,
    contigs: list[tuple[str, int]],
    reads: list[tuple[str, int, int, str, str | None]],
    *,
    comments: list[str] | None = None,
) -> Path:
    header: dict = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": name, "LN": length} for name, length in contigs],
    }
    if comments:
        header["CO"] = comments
    unsorted = path.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for qname, tid, pos0, seq, barcode in reads:
            aln = pysam.AlignedSegment(out.header)
            aln.query_name = qname
            aln.query_sequence = seq
            aln.flag = 0
            aln.reference_id = tid
            aln.reference_start = pos0
            aln.mapping_quality = 60
            aln.cigarstring = f"{len(seq)}M"
            aln.query_qualities = [35] * len(seq)
            if barcode is not None:
                aln.set_tag("CB", barcode)
            out.write(aln)
    pysam.sort("-o", str(path), str(unsorted))
    unsorted.unlink(missing_ok=True)
    pysam.index(str(path))
    return path


def _write_vcf(
    path: Path,
    contigs: list[tuple[str, int]],
    records: list[tuple[str, int, str, str, str]],
    *,
    samples: list[str] | None = None,
    compress: bool = False,
) -> Path:
    sample_list = samples or ["S1"]
    lines = ["##fileformat=VCFv4.2"]
    for name, length in contigs:
        lines.append(f"##contig=<ID={name},length={length}>")
    lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(sample_list))
    for chrom, pos1, ref, alt, gts in records:
        lines.append(f"{chrom}\t{pos1}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gts}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    if compress:
        gz = path.with_suffix(".vcf.gz")
        pysam.tabix_compress(str(path), str(gz), force=True)
        pysam.tabix_index(str(gz), preset="vcf", force=True)
        return gz
    return path


# ---------------------------------------------------------------------------
# Unit tests for wasp2.contigs
# ---------------------------------------------------------------------------


@pytest.mark.unit
@pytest.mark.parametrize(
    ("left", "right"),
    [
        (["chr1", "chr2"], ["1", "2"]),
        (["1", "2"], ["chr1"]),
        (["chrM"], ["MT"]),
        (["MT"], ["chrM"]),
    ],
)
def test_validate_contig_overlap_prefix_mismatch(left: list[str], right: list[str]) -> None:
    with pytest.raises(ContigMismatchError) as exc_info:
        validate_contig_overlap("BAM", left, "VCF", right)
    msg = str(exc_info.value)
    assert "chr" in msg.lower()
    assert "BAM" in msg and "VCF" in msg


@pytest.mark.unit
def test_validate_contig_overlap_non_prefix_mismatch() -> None:
    with pytest.raises(ContigMismatchError) as exc_info:
        validate_contig_overlap("BAM", ["chr1", "chr2"], "VCF", ["NC_000001.11"])
    msg = str(exc_info.value)
    assert "assembly" in msg.lower()
    assert "chr1" in msg and "NC_000001.11" in msg


@pytest.mark.unit
def test_validate_contig_overlap_valid_subset_partial_and_empty() -> None:
    # Legitimate subset: chr21 subset of chr1..chr22
    validate_contig_overlap("BAM", ["chr1", "chr2", "chr21", "chr22"], "VCF", ["chr21"])
    # Legitimate partial overlap: {chr1, chr2} intersect {chr1}
    validate_contig_overlap("BAM", ["chr1"], "VCF", ["chr1", "chr2"])
    # Empty right allowed by default
    validate_contig_overlap("BAM", ["chr1"], "VCF", [])
    # Empty right disallowed when allow_empty_right=False
    with pytest.raises(ContigMismatchError):
        validate_contig_overlap("BAM", ["chr1"], "VCF", [], allow_empty_right=False)


@pytest.mark.unit
def test_validate_bam_contigs_against_bed_and_names(tmp_path: Path) -> None:
    bam = _write_bam(
        tmp_path / "reads.bam",
        [("chr1", 1000), ("chr2", 1000)],
        [("r1", 0, 100, "A" * 50, "CB1")],
    )
    assert read_bam_contigs(bam) == ("chr1", "chr2")

    ok_bed = tmp_path / "ok.bed"
    ok_bed.write_text("#comment\nchr1\t10\t11\tA\tG\n1\t20\t21\tA\tG\n", encoding="utf-8")
    validate_bam_contigs_against_bed(bam, ok_bed)

    empty_bed = tmp_path / "empty.bed"
    empty_bed.write_text("", encoding="utf-8")
    validate_bam_contigs_against_bed(bam, empty_bed)

    bad_bed = tmp_path / "bad.bed"
    bad_bed.write_text("1\t10\t11\tA\tG\n2\t20\t21\tC\tT\n", encoding="utf-8")
    with pytest.raises(ContigMismatchError, match="chr"):
        validate_bam_contigs_against_bed(bam, bad_bed)

    with pytest.raises(ContigMismatchError, match="chr"):
        validate_bam_contigs_against_names(bam, ["1", "2"])


# ---------------------------------------------------------------------------
# End-to-end CLI & API tests across all 6 counting and mapping paths
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("with_region", [False, True])
def test_cli_count_variants_snv_contig_mismatch(tmp_path: Path, with_region: bool) -> None:
    bam = _write_bam(
        tmp_path / "reads.bam",
        [("chr1", 1000)],
        [("r1", 0, 80, "A" * 60, None)],
    )
    vcf = _write_vcf(
        tmp_path / "variants.vcf",
        [("1", 1000)],
        [("1", 100, "A", "G", "0|1")],
    )
    out = tmp_path / "counts.tsv"
    args = ["count-variants", str(bam), str(vcf), "--samples", "S1", "-o", str(out)]
    if with_region:
        bed = tmp_path / "regions.bed"
        bed.write_text("1\t50\t200\tpeak1\n", encoding="utf-8")
        args.extend(["-r", str(bed)])

    res = CLI_RUNNER.invoke(count_app, args)
    assert res.exit_code == 2, (_plain(res), res.exception)
    assert "chr" in _plain(res).lower()
    assert not out.exists()


def test_api_make_count_df_contig_mismatch(tmp_path: Path) -> None:
    bam = _write_bam(
        tmp_path / "reads.bam",
        [("chr1", 1000)],
        [("r1", 0, 80, "A" * 60, None)],
    )
    df = pl.DataFrame({"chrom": ["1"], "pos": [100], "ref": ["A"], "alt": ["G"]}).with_columns(
        pl.col("chrom").cast(pl.Categorical)
    )

    with pytest.raises(ContigMismatchError):
        count_alleles.make_count_df(str(bam), df)


@pytest.mark.parametrize("mismatch_kind", ["bam_vs_vcf", "vcf_vs_fasta"])
@pytest.mark.parametrize("mode", ["indel", "joint"])
def test_cli_count_variants_direct_indel_joint_contig_mismatch(
    tmp_path: Path, mismatch_kind: str, mode: str
) -> None:
    seq = "".join(random.Random(7).choices("ACGT", k=400))
    if mismatch_kind == "bam_vs_vcf":
        ref = _write_fasta(tmp_path / "ref.fa", {"1": seq})
        bam = _write_bam(
            tmp_path / "reads.bam",
            [("chr1", 400)],
            [("r1", 0, 150, seq[150:250], None)],
        )
        vcf = _write_vcf(
            tmp_path / "variants.vcf",
            [("1", 400)],
            [("1", 200, seq[199], seq[199] + "AC", "0|1")],
            compress=True,
        )
    else:
        ref = _write_fasta(tmp_path / "ref.fa", {"chr1": seq})
        bam = _write_bam(
            tmp_path / "reads.bam",
            [("chr1", 400)],
            [("r1", 0, 150, seq[150:250], None)],
        )
        vcf = _write_vcf(
            tmp_path / "variants.vcf",
            [("1", 400)],
            [("1", 200, seq[199], seq[199] + "AC", "0|1")],
            compress=True,
        )

    out = tmp_path / "direct.tsv"
    res = CLI_RUNNER.invoke(
        count_app,
        [
            "count-variants",
            str(bam),
            str(vcf),
            "--variants",
            mode,
            "--reference",
            str(ref),
            "--samples",
            "S1",
            "-o",
            str(out),
        ],
    )
    output = _plain(res)
    assert res.exit_code == 2, (output, res.exception)
    assert "No eligible targets" not in output
    assert "chr" in output.lower()
    assert not out.exists()
    assert not Path(f"{out}.evidence.tsv").exists()


@pytest.mark.parametrize("mismatch_kind", ["vcf_vs_fasta", "bam_vs_vcf"])
def test_cli_count_variants_certified_indel_contig_mismatch(
    tmp_path: Path, mismatch_kind: str
) -> None:
    seq = "".join(random.Random(19).choices("ACGT", k=400))
    if mismatch_kind == "vcf_vs_fasta":
        ref = _write_fasta(tmp_path / "ref.fa", {"chr1": seq})
        vcf = _write_vcf(
            tmp_path / "variants.vcf",
            [("1", 400)],
            [("1", 200, seq[199], seq[199] + "AC", "0|1")],
        )
        bam_chrom = "chr1"
    else:
        ref = _write_fasta(tmp_path / "ref.fa", {"1": seq})
        vcf = _write_vcf(
            tmp_path / "variants.vcf",
            [("1", 400)],
            [("1", 200, seq[199], seq[199] + "AC", "0|1")],
        )
        bam_chrom = "chr1"

    prov = {
        "schema": SCHEMA_COMBINATORICS_BUNDLE_V1,
        "variants_mode": "indel",
        "indel_constructor": "twin5p",
        "indel_background_policy": "marginalized",
        "max_indel_len": 20,
        "sample": "S1",
        "reference_sha256": sha256_file(ref),
        "variant_sha256": sha256_file(vcf),
        "mask_snvs_bed_sha256": None,
        "emit_haplotype_inferred": False,
    }
    bam = _write_bam(
        tmp_path / "cert.bam",
        [(bam_chrom, 400)],
        [("r1", 0, 150, seq[150:250], None)],
        comments=[f"{BAM_HEADER_PROVENANCE_PREFIX}{json.dumps(prov, separators=(',', ':'))}"],
    )
    out = tmp_path / "cert_counts.tsv"
    res = CLI_RUNNER.invoke(
        count_app,
        [
            "count-variants",
            str(bam),
            str(vcf),
            "--variants",
            "indel",
            "--reference",
            str(ref),
            "--samples",
            "S1",
            "-o",
            str(out),
        ],
    )
    output = _plain(res)
    assert res.exit_code == 2, (output, res.exception)
    assert "chr" in output.lower()
    assert not out.exists()


def test_cli_count_cohort_contig_mismatch_pre_hash(tmp_path: Path, monkeypatch) -> None:
    bam = _write_bam(
        tmp_path / "donor_a.bam",
        [("chr1", 1000)],
        [("r1", 0, 80, "A" * 60, None)],
    )
    vcf = _write_vcf(
        tmp_path / "cohort.vcf",
        [("1", 1000)],
        [("1", 100, "A", "G", "0|1")],
        samples=["vcf_a"],
        compress=True,
    )
    manifest = tmp_path / "donors.tsv"
    manifest.write_text(
        f"donor_id\tvcf_sample\tbam\ndonor_a\tvcf_a\t{bam.name}\n",
        encoding="utf-8",
    )
    out_dir = tmp_path / "locked_out"

    hashed_paths: list[Path] = []
    real_sha256 = cohort_mod._sha256

    def spy_sha256(path: Path) -> str:
        hashed_paths.append(path)
        return real_sha256(path)

    monkeypatch.setattr(cohort_mod, "_sha256", spy_sha256)

    res = CLI_RUNNER.invoke(
        count_app,
        ["count-cohort", str(manifest), str(vcf), str(out_dir), "--unit", "snv"],
    )
    output = _plain(res)
    assert res.exit_code == 2, (output, res.exception)
    assert "chr" in output.lower()
    assert not out_dir.exists()
    assert hashed_paths == []


@pytest.mark.parametrize("use_rust", [True, False])
def test_api_make_count_matrix_sc_contig_mismatch(tmp_path: Path, use_rust: bool) -> None:
    bam = _write_bam(
        tmp_path / "sc.bam",
        [("chr1", 1000)],
        [("r1", 0, 80, "A" * 60, "CELL1")],
    )
    df = pl.DataFrame({"chrom": ["1"], "pos": [100], "ref": ["A"], "alt": ["G"]})
    with pytest.raises(ContigMismatchError):
        count_alleles_sc.make_count_matrix(
            bam_file=str(bam),
            df=df,
            bc_dict={"CELL1": 0},
            use_rust=use_rust,
        )


def test_cli_count_variants_sc_contig_mismatch(tmp_path: Path) -> None:
    bam = _write_bam(
        tmp_path / "sc.bam",
        [("chr1", 1000)],
        [("r1", 0, 80, "A" * 60, "CELL1")],
    )
    vcf = _write_vcf(
        tmp_path / "variants.vcf",
        [("1", 1000)],
        [("1", 100, "A", "G", "0|1")],
    )
    barcodes = tmp_path / "barcodes.txt"
    barcodes.write_text("CELL1\n", encoding="utf-8")
    out = tmp_path / "sc.h5ad"

    res = CLI_RUNNER.invoke(
        count_app,
        [
            "count-variants-sc",
            str(bam),
            str(vcf),
            str(barcodes),
            "--samples",
            "S1",
            "-o",
            str(out),
        ],
    )
    output = _plain(res)
    assert res.exit_code == 2, (output, res.exception)
    assert "chr" in output.lower()
    assert not out.exists()


def test_cli_and_unified_make_reads_snv_contig_mismatch(tmp_path: Path) -> None:
    bam = _write_bam(
        tmp_path / "reads.bam",
        [("chr1", 1000)],
        [("r1", 0, 80, "A" * 60, None)],
    )
    vcf = _write_vcf(
        tmp_path / "variants.vcf",
        [("1", 1000)],
        [("1", 100, "A", "G", "0|1")],
    )
    out_dir = tmp_path / "remap_snv"

    res = CLI_RUNNER.invoke(
        map_app,
        [
            "make-reads",
            str(bam),
            str(vcf),
            "--samples",
            "S1",
            "--single",
            "--out",
            str(out_dir),
        ],
    )
    output = _plain(res)
    assert res.exit_code == 2, (output, res.exception)
    assert "chr" in output.lower()
    assert not (out_dir / "reads_wasp_data_files.json").exists()

    with pytest.raises(ContigMismatchError):
        run_make_remap_reads_unified(
            bam_file=str(bam),
            variant_file=str(vcf),
            samples=["S1"],
            out_dir=str(tmp_path / "unified_out"),
        )


@pytest.mark.parametrize("mismatch_kind", ["vcf_vs_fasta", "bam_vs_vcf"])
def test_cli_make_reads_indel_contig_mismatch(tmp_path: Path, mismatch_kind: str) -> None:
    seq = "".join(random.Random(23).choices("ACGT", k=1000))
    if mismatch_kind == "vcf_vs_fasta":
        ref = _write_fasta(tmp_path / "ref.fa", {"chr1": seq})
        bam = _write_bam(
            tmp_path / "reads.bam",
            [("chr1", 1000)],
            [("r1", 0, 450, seq[450:550], None)],
        )
        vcf = _write_vcf(
            tmp_path / "variants.vcf",
            [("1", 1000)],
            [("1", 501, seq[500], seq[500] + "GG", "0|1")],
        )
    else:
        ref = _write_fasta(tmp_path / "ref.fa", {"1": seq})
        bam = _write_bam(
            tmp_path / "reads.bam",
            [("chr1", 1000)],
            [("r1", 0, 450, seq[450:550], None)],
        )
        vcf = _write_vcf(
            tmp_path / "variants.vcf",
            [("1", 1000)],
            [("1", 501, seq[500], seq[500] + "GG", "0|1")],
        )

    out_dir = tmp_path / "out_indel"
    marker = out_dir / "combinatorics_indels_state" / "previous"
    marker.parent.mkdir(parents=True)
    marker.write_text("saved", encoding="utf-8")

    res = CLI_RUNNER.invoke(
        map_app,
        [
            "make-reads",
            str(bam),
            str(vcf),
            "--samples",
            "S1",
            "--single",
            "--variants",
            "indel",
            "--reference",
            str(ref),
            "--bam-unclipped-fallback",
            "--out",
            str(out_dir),
        ],
    )
    output = _plain(res)
    assert res.exit_code == 2, (output, res.exception)
    assert "chr" in output.lower()
    assert marker.read_text(encoding="utf-8") == "saved"


# ---------------------------------------------------------------------------
# Negative controls: legitimate subset, partial overlap, and 0-het VCF
# ---------------------------------------------------------------------------


def test_legitimate_subset_partial_overlap_and_zero_het_controls(tmp_path: Path) -> None:
    bam = _write_bam(
        tmp_path / "reads.bam",
        [("chr1", 1000), ("chr21", 1000)],
        [("r1", 1, 80, "A" * 60, None)],
    )

    # 1. Subset: VCF has only chr21 while BAM has chr1 + chr21
    vcf_subset = _write_vcf(
        tmp_path / "subset.vcf",
        [("chr21", 1000)],
        [("chr21", 100, "A", "G", "0|1")],
    )
    out_sub = tmp_path / "subset_counts.tsv"
    res_sub = CLI_RUNNER.invoke(
        count_app,
        ["count-variants", str(bam), str(vcf_subset), "--samples", "S1", "-o", str(out_sub)],
    )
    assert res_sub.exit_code == 0, (_plain(res_sub), res_sub.exception)
    assert out_sub.is_file()

    # 2. Partial overlap: VCF has chr21 + chrUn_extra, BAM has chr1 + chr21
    vcf_partial = _write_vcf(
        tmp_path / "partial.vcf",
        [("chr21", 1000), ("chrUn_extra", 1000)],
        [("chr21", 100, "A", "G", "0|1"), ("chrUn_extra", 100, "C", "T", "0|1")],
    )
    out_part = tmp_path / "partial_counts.tsv"
    res_part = CLI_RUNNER.invoke(
        count_app,
        ["count-variants", str(bam), str(vcf_partial), "--samples", "S1", "-o", str(out_part)],
    )
    assert res_part.exit_code == 0, (_plain(res_part), res_part.exception)
    assert out_part.is_file()

    # 3. 0-het VCF: all homozygous sites -> empty variant BED must NOT raise ContigMismatchError
    vcf_zero = _write_vcf(
        tmp_path / "zero_het.vcf",
        [("1", 1000)],
        [("1", 100, "A", "G", "0|0")],
    )
    out_zero_dir = tmp_path / "zero_het_map"
    res_zero = CLI_RUNNER.invoke(
        map_app,
        [
            "make-reads",
            str(bam),
            str(vcf_zero),
            "--samples",
            "S1",
            "--single",
            "--out",
            str(out_zero_dir),
        ],
    )
    assert res_zero.exit_code == 0, (_plain(res_zero), res_zero.exception)
