"""Direct bulk and single-cell counts on a small repeat with known alleles."""

import csv
import re
from pathlib import Path

import anndata as ad
import pysam
import pytest
from typer.testing import CliRunner

from counting.__main__ import app

LEFT = "TGCACGATCTGAGTTACCGGTATACAGTGACTTCGACCAAGCTACTGTCGGTACGTAAGCTACC"
RIGHT = "AC" * 7 + "GGCTAGATCGTGTTAAGGCTGCAAGCTACTGTGCGCCTGATTGGTACGTAAGCTACC"
SEQ = "G" * (100 - len(LEFT)) + LEFT + "T" + RIGHT
FOCAL = (101, "T", "TAC", "0|1")
SNV = (95, SEQ[94], "C", "1|0")
REF = LEFT[-18:] + "T" + RIGHT[:30]
ALT = LEFT[-18:] + "TAC" + RIGHT[:30]


def vcf(path, records, sample="D"):
    header = (
        "##fileformat=VCFv4.2\n##contig=<ID=chrT,length=250>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    )
    lines = [header + ("\tFORMAT\t" + sample if sample else "")]
    for pos, ref, alt, gt in records:
        lines.append(
            f"chrT\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t." + ("\tGT\t" + gt if sample else "")
        )
    path.write_text("\n".join(lines) + "\n")
    return Path(pysam.tabix_index(str(path), preset="vcf"))


def write_bam(path, rows, comments=(), tagged=False):
    header = {"SQ": [{"SN": "chrT", "LN": 250}], "CO": list(comments)}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for name, cell, bases, cigar, flag in rows:
            read = pysam.AlignedSegment()
            read.query_name = name
            read.query_sequence = bases
            read.flag = flag
            read.reference_id = 0
            read.reference_start = 82
            read.mapping_quality = 60
            read.cigarstring = cigar
            read.query_qualities = [35] * len(bases)
            read.set_tag("CB", cell)
            if tagged:
                read.set_tag("WI", "old")
            out.write(read)
    pysam.index(str(path))


@pytest.fixture
def inputs(tmp_path):
    ref = tmp_path / "ref.fa"
    ref.write_text(">chrT\n" + SEQ.ljust(250, "A") + "\n")
    pysam.faidx(str(ref))
    variants = vcf(tmp_path / "donor.vcf", [SNV, FOCAL])
    bam = tmp_path / "reads.bam"
    write_bam(
        bam,
        [
            ("ref", "A", REF, "49M", 0),
            ("alt", "B", ALT, "19M2I30M", 0),
            ("short", "A", LEFT[-18:] + "TAC", "21M", 0),
            ("dup", "A", REF, "49M", 1024),
            ("pair", "B", ALT, "19M2I30M", 65),
            ("pair", "B", REF, "49M", 129),
        ],
    )
    return bam, variants, ref


def count(inputs, out, *options, mode="indel", cells=None):
    bam, variants, ref = inputs
    args = ["count-variants-sc" if cells else "count-variants", bam, variants]
    if cells:
        args.append(cells)
    if ref:
        args.extend(["--reference", ref])
    runner = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})
    return runner.invoke(app, list(map(str, [*args, "--variants", mode, "-o", out, *options])))


def plain_output(result) -> str:
    return re.sub(r"\x1b\[[0-9;]*m", "", result.output)


def table(path):
    with open(path) as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


@pytest.mark.parametrize("single_cell", [False, True])
@pytest.mark.parametrize(
    "flag",
    [
        pytest.param(0, id="primary"),
        pytest.param(0x400, id="duplicate"),
        pytest.param(0x100, id="secondary"),
        pytest.param(0x800, id="supplementary"),
        pytest.param(0x200, id="failed-qc"),
    ],
)
def test_joint_snv_record_eligibility(inputs, tmp_path, single_cell, flag):
    """Adding an indel must preserve the assay's existing SNV flag policy."""
    bam, variants, fasta = inputs
    cells = tmp_path / "cells"
    cells.write_text("A\nB\n")
    alt = REF[:12] + SNV[2] + REF[13:]
    write_bam(
        bam,
        [
            ("anchor", "A", REF, "49M", 0),
            ("ref", "A", REF, "49M", flag),
            ("alt", "A", alt, "49M", flag),
        ],
    )
    eligible = flag in (0, 0x200) or (flag == 0x400 and not single_cell)
    expected = (2, 1) if eligible else (1, 0)
    for mode in ("snv", "joint"):
        out = tmp_path / (mode + (".h5ad" if single_cell else ".tsv"))
        result = count(
            (bam, variants, fasta if mode == "joint" else None),
            out,
            "--sample",
            "D",
            mode=mode,
            cells=cells if single_cell else None,
        )
        assert result.exit_code == 0, (result.output, result.exception)
        if single_cell:
            matrix = ad.read_h5ad(out)
            column = list(matrix.var["pos"].astype(int)).index(SNV[0])
            assert tuple(matrix.layers[k][0, column] for k in ("ref", "alt")) == expected
            assert matrix.X[1, column] == 0
        else:
            row = next(r for r in table(out) if int(r["pos"]) == SNV[0])
            assert (int(row["ref_count"]), int(row["alt_count"])) == expected
        if mode == "joint" and flag:
            # A flagged record admitted for an SNV must still be excluded at the indel.
            evidence = table(f"{out}.evidence.tsv")
            indel = next(r for r in evidence if int(r["pos"]) == FOCAL[0])
            assert (
                sum(int(indel[k]) for k in ("REF", "ALT", "OTHER", "AMBIGUOUS", "INSUFFICIENT"))
                == 1
            )


@pytest.mark.parametrize("span", [98, 100])
def test_matched_intervals_near_contig_start(inputs, tmp_path, span):
    """Both alleles have the same 18 bases before the focal site."""
    bam, _, _ = inputs
    seq = SEQ.ljust(250, "A")[82 : 82 + span]
    alt = seq[:19] + "AC" + seq[19:]
    write_bam(
        bam,
        [
            ("ref", "A", seq, f"{span}M", 0),
            ("alt", "B", alt, f"19M2I{span - 19}M", 0),
        ],
    )
    out = tmp_path / "edge.tsv"
    result = count(inputs, out)
    assert result.exit_code == 0, (result.output, result.exception)
    (row,) = table(f"{out}.evidence.tsv")
    assert (row["REF"], row["ALT"], row["INSUFFICIENT"]) == ("1", "1", "0")


def test_direct_repeat_and_conflicting_fragment(inputs, tmp_path):
    out = tmp_path / "bulk.tsv"
    result = count(inputs, out)
    assert result.exit_code == 0, (result.output, result.exception)
    assert "cannot verify genotype completeness" in plain_output(result)
    (row,) = table(out)
    assert (row["pos"], row["ref_count"], row["alt_count"]) == ("101", "1", "1")
    (evidence,) = table(f"{out}.evidence.tsv")
    assert evidence["AMBIGUOUS"] == "2"
    assert evidence["completeness"] == "unverified"


def test_panel_keeps_homozygous_background_indel(inputs, tmp_path):
    bam, _, ref = inputs
    panel = vcf(tmp_path / "targets.vcf", [FOCAL], sample=None)
    donor = vcf(tmp_path / "background.vcf", [FOCAL, (118, SEQ[117], SEQ[117] + "GTGCAA", "1/1")])
    seq = ALT[:38] + "GTGCAA" + ALT[38:]
    write_bam(bam, [("alt", "A", seq, "19M2I17M6I13M", 0)])
    out = tmp_path / "bulk.tsv"
    result = count((bam, panel, ref), out, "--background-vcf", donor, mode="joint")
    assert result.exit_code == 0, (result.output, result.exception)
    (row,) = table(out)
    assert (row["pos"], row["GT"], row["alt_count"]) == ("101", "0|1", "1")
    assert table(f"{out}.evidence.tsv")[0]["paths"] == "1"


@pytest.mark.parametrize("gt", ["./.", "1/1"])
def test_incomplete_or_discordant_genotypes_are_withheld(inputs, tmp_path, gt):
    donor = vcf(tmp_path / "background.vcf", [(101, "T", "TAC", gt)])
    out = tmp_path / "bulk.tsv"
    result = count(inputs, out, "--background-vcf", donor)
    assert result.exit_code != 0 and not out.exists()
    assert "genotype" in table(f"{out}.evidence.tsv")[0]["status"]


def test_joint_barcodes_are_part_of_fragment_identity(inputs, tmp_path):
    bam, _, _ = inputs
    cells = tmp_path / "cells"
    cells.write_text("B\nA\n")
    write_bam(
        bam,
        [
            ("same", "A", REF, "49M", 0),
            ("same", "B", ALT, "19M2I30M", 0),
            ("skip", "C", REF, "49M", 0),
            ("short", "A", LEFT[-18:] + "TAC", "21M", 0),
        ],
    )
    out = tmp_path / "cells.h5ad"
    result = count(inputs, out, mode="joint", cells=cells)
    assert result.exit_code == 0, (result.output, result.exception)
    matrix = ad.read_h5ad(out)
    assert list(matrix.obs_names) == ["B", "A"]
    assert list(matrix.var_names) == [f"chrT:95:{SNV[1]}>C", "chrT:101:T>TAC"]
    assert matrix.layers["ref"].toarray().tolist() == [[1, 0], [2, 1]]
    assert matrix.layers["alt"].toarray().tolist() == [[0, 1], [0, 0]]
    assert matrix.layers["ambiguous"][1, 1] == 1
    assert matrix.X[1, 1] == 1


@pytest.mark.parametrize("bad_header", [True, False])
def test_damaged_certificate_cannot_fall_back(inputs, tmp_path, bad_header):
    bam, _, _ = inputs
    comments = ["wasp2_combinatorics_provenance:{}"] if bad_header else []
    write_bam(bam, [("read", "A", REF, "49M", 0)], comments, tagged=True)
    out = tmp_path / "bulk.tsv"
    result = count(inputs, out)
    assert result.exit_code != 0 and "provenance" in plain_output(result)
    assert not out.exists()


@pytest.mark.parametrize(
    "flags", [("--no-rust",), ("--emit-haplotype-inferred",), ("--samples", "unknown")]
)
def test_unsupported_inputs_fail_closed(inputs, tmp_path, flags):
    out = tmp_path / "bulk.tsv"
    result = count(inputs, out, *flags)
    assert result.exit_code == 2 and not out.exists()


def test_reference_required_for_ordinary_bam(inputs, tmp_path):
    bam, variants, _ = inputs
    result = count((bam, variants, None), tmp_path / "out")
    assert result.exit_code == 2 and "--reference" in plain_output(result)


def test_joint_region_counts_fragment_once(inputs, tmp_path):
    region = tmp_path / "region.bed"
    region.write_text("chrT\t80\t130\tR\n")
    out = tmp_path / "joint.tsv"
    bam, variants, _ = inputs

    def counts():
        return {
            int(row["pos"]): (int(row["ref_count"]), int(row["alt_count"])) for row in table(out)
        }

    # All five names overlap the SNV, including the duplicate-marked read.
    # Only the unmarked full-length REF and ALT reads resolve the indel.
    result = count((bam, variants, None), out, "--region", region, mode="snv")
    assert result.exit_code == 0, (result.output, result.exception)
    assert counts() == {SNV[0]: (5, 0)}

    result = count(inputs, out, "--region", region, mode="joint")
    assert result.exit_code == 0, (result.output, result.exception)
    assert counts() == {SNV[0]: (5, 0), FOCAL[0]: (0, 0)}

    result = count(inputs, out, "--region", region, "--dedup-scope", "per-target", mode="joint")
    assert result.exit_code == 0, (result.output, result.exception)
    assert counts() == {SNV[0]: (5, 0), FOCAL[0]: (1, 1)}


@pytest.mark.parametrize("single_cell", [False, True])
def test_joint_preserves_snv_votes_for_equally_eligible_fragments(inputs, tmp_path, single_cell):
    """Compare the same SNV before and after adding an indel to the analysis."""
    bam, variants, ref = inputs
    cells = tmp_path / "barcodes"
    cells.write_text("A\nB\n")
    alt = REF[:12] + SNV[2] + REF[13:]
    write_bam(
        bam,
        [
            ("pair", "A", REF, "49M", 65),
            ("pair", "A", REF, "49M", 129),
            ("pair" if single_cell else "alt", "B", alt, "49M", 0),
        ],
    )
    for mode in ("snv", "joint"):
        out = tmp_path / (mode + (".h5ad" if single_cell else ".tsv"))
        result = count(
            (bam, variants, ref if mode == "joint" else None),
            out,
            "--sample",
            "D",
            mode=mode,
            cells=cells if single_cell else None,
        )
        assert result.exit_code == 0, (result.output, result.exception)
        if single_cell:
            matrix = ad.read_h5ad(out)
            assert list(matrix.obs_names) == ["A", "B"]
            assert int(matrix.var.iloc[0]["pos"]) == SNV[0]
            assert matrix.layers["ref"].toarray()[:, 0].tolist() == [1, 0]
            assert matrix.layers["alt"].toarray()[:, 0].tolist() == [0, 1]
        else:
            row = next(r for r in table(out) if int(r["pos"]) == SNV[0])
            assert (row["ref_count"], row["alt_count"]) == ("1", "1")


def _write_certified_bam(
    path: Path, ref: Path, variants: Path, mode: str, sample: str = "D"
) -> None:
    import json

    from wasp2.combinatorics_indels import (
        BAM_HEADER_PROVENANCE_PREFIX,
        SCHEMA_COMBINATORICS_BUNDLE_V1,
        sha256_file,
    )

    prov = {
        "schema": SCHEMA_COMBINATORICS_BUNDLE_V1,
        "variants_mode": mode,
        "indel_constructor": "twin5p",
        "indel_background_policy": "marginalized",
        "max_indel_len": 20,
        "sample": sample,
        "reference_sha256": sha256_file(ref),
        "variant_sha256": sha256_file(variants),
        "mask_snvs_bed_sha256": None,
        "emit_haplotype_inferred": False,
    }
    write_bam(
        path,
        [("ref", "A", REF, "49M", 0)],
        comments=[f"{BAM_HEADER_PROVENANCE_PREFIX}{json.dumps(prov, separators=(',', ':'))}"],
    )


@pytest.mark.parametrize("single_cell", [False, True])
def test_certified_bulk_and_sc_joint_reject_unphased_het_snvs(inputs, tmp_path, single_cell):
    """DEF-07: certified bulk & SC --variants joint must fail closed on unphased het SNVs."""
    _, _, ref = inputs
    unphased_vcf = vcf(
        tmp_path / "unphased.vcf",
        [(SNV[0], SNV[1], SNV[2], "0/1"), (FOCAL[0], FOCAL[1], FOCAL[2], "0|1")],
    )
    cert_bam = tmp_path / "cert_joint.bam"
    _write_certified_bam(cert_bam, ref, unphased_vcf, mode="joint")

    cells = tmp_path / "cells.txt"
    cells.write_text("A\nB\n")
    out = tmp_path / ("cert_sc.h5ad" if single_cell else "cert_bulk.tsv")
    result = count(
        (cert_bam, unphased_vcf, ref),
        out,
        "--samples",
        "D",
        mode="joint",
        cells=cells if single_cell else None,
    )
    output = plain_output(result)
    assert result.exit_code == 2, (output, result.exception)
    assert "--variants joint requires phased heterozygous SNVs" in output
    assert not out.exists()


@pytest.mark.parametrize("single_cell", [False, True])
def test_direct_ordinary_bam_joint_still_counts_unphased_snvs_and_indels(
    inputs, tmp_path, single_cell
):
    """DEF-07 non-regression: direct ordinary-BAM joint mode still accepts unphased 0/1 SNVs & indels."""
    bam, _, ref = inputs
    unphased_vcf = vcf(
        tmp_path / "unphased_direct.vcf",
        [(SNV[0], SNV[1], SNV[2], "0/1"), (FOCAL[0], FOCAL[1], FOCAL[2], "0/1")],
    )
    cells = tmp_path / "cells.txt"
    cells.write_text("A\nB\n")
    out = tmp_path / ("direct_sc.h5ad" if single_cell else "direct_bulk.tsv")
    result = count(
        (bam, unphased_vcf, ref),
        out,
        "--samples",
        "D",
        mode="joint",
        cells=cells if single_cell else None,
    )
    assert result.exit_code == 0, (plain_output(result), result.exception)
    if single_cell:
        matrix = ad.read_h5ad(out)
        assert list(matrix.var["pos"].astype(int)) == [SNV[0], FOCAL[0]]
    else:
        rows = {int(r["pos"]): r for r in table(out)}
        assert set(rows) == {SNV[0], FOCAL[0]}


@pytest.mark.parametrize("mode", ["indel", "joint"])
def test_sc_count_variants_certified_indel_joint_rejects_include_multiallelic_rc2(
    inputs, tmp_path, monkeypatch, mode
):
    """DEF-05a: certified SC indel/joint rejects --include-multiallelic with rc=2 before certificate hashing."""
    from counting import direct_counting

    _, variants, ref = inputs
    cert_bam = tmp_path / f"cert_sc_{mode}.bam"
    _write_certified_bam(cert_bam, ref, variants, mode=mode)
    cells = tmp_path / "cells.txt"
    cells.write_text("A\nB\n")
    out = tmp_path / f"cert_sc_{mode}.h5ad"

    def fail_if_called(*args, **kwargs):
        raise AssertionError(
            "validate_sc_certificate should not run when --include-multiallelic is passed"
        )

    monkeypatch.setattr(direct_counting, "validate_sc_certificate", fail_if_called)

    result = count(
        (cert_bam, variants, ref),
        out,
        "--samples",
        "D",
        "--include-multiallelic",
        mode=mode,
        cells=cells,
    )
    output = plain_output(result)
    assert result.exit_code == 2, (output, result.exception)
    assert "biallelic" in output.lower()
    assert not out.exists()
