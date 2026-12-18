"""Verify phase sets and donor selection through the installed mapping command."""

import re
import subprocess
import sys
from itertools import product

import pysam
import pytest
from tests.mapping.test_single_sample_snv_phase import inputs, records
from typer.testing import CliRunner

from mapping.__main__ import app

CLI_RUNNER = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})


def plain_output(result) -> str:
    return re.sub(r"\x1b\[[0-9;]*m", "", result.output)


def panel(
    root, rows, *, paired=False, encoding="vcf", samples="A,B", options=(), gap=False, donor_b=None
):
    bam, _ = inputs(root, [], paired=paired)
    if gap:
        with pysam.AlignmentFile(bam) as source:
            reads = list(source)
            header = source.header
        reads[0].cigarstring = "5M1D19M"
        with pysam.AlignmentFile(bam, "wb", header=header) as dest:
            for read in reads:
                dest.write(read)
        pysam.index(bam)
    header = pysam.VariantHeader()
    header.contigs.add("chr1", length=1000)
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header.add_line('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">')
    for name in ["A", "B", "unused"]:
        header.add_sample(name)
    panel_path = root / f"panel.{encoding}"
    mode = {"bcf": "wb", "vcf.gz": "wz", "vcf": "w"}[encoding]
    with pysam.VariantFile(panel_path, mode, header=header) as out:
        for pos, alleles, gt, block in rows:
            rec = out.new_record(contig="chr1", start=pos, alleles=tuple(alleles))
            rec.samples["A"]["GT"] = tuple(map(int, gt[::2]))
            rec.samples["A"].phased = "|" in gt
            if block is not None:
                rec.samples["A"]["PS"] = block
            rec.samples["B"]["GT"] = (0, 0)
            if donor_b:
                b_gt, phase_set = donor_b[pos]
                rec.samples["B"]["GT"] = b_gt
                rec.samples["B"].phased = True
                rec.samples["B"]["PS"] = phase_set
            rec.samples["unused"]["GT"] = (0, 1)
            out.write(rec)
    return CLI_RUNNER.invoke(
        app,
        [
            "make-reads",
            bam,
            str(panel_path),
            "--samples",
            samples,
            "--paired" if paired else "--single",
            "--outdir",
            str(root / "out"),
            *options,
        ],
    )


@pytest.mark.parametrize("encoding", ["vcf", "vcf.gz", "bcf"])
@pytest.mark.parametrize("samples", ["A,B", "B,A"])
@pytest.mark.parametrize("block", [7, 9, None])
def test_phase_blocks_across_overlapping_mates(tmp_path, encoding, samples, block):
    rows = [(105, "AC", "0|1", 7), (112, "AC", "0|1", 7), (130, "AC", "0|1", block)]
    run = panel(
        tmp_path, rows, paired=True, encoding=encoding, samples=samples, options=["--phased"]
    )
    assert run.exit_code == 0, (run.output, run.exception)
    one, two = [records(tmp_path / f"out/input_swapped_alleles_r{i}.fq") for i in (1, 2)]
    observed = []
    for (n1, s1, q1), (n2, s2, q2) in zip(one, two, strict=True):
        assert n1[:-2] == n2[:-2] and q1 == q2[::-1]
        s2 = s2.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        assert s1[5] == s1[12] == s2[2]
        observed.append(s1[5] + s2[20])
    expected = ["CC"] if block == 7 else ["AC", "CA", "CC"]
    assert observed == expected


@pytest.mark.parametrize("encoding", ["vcf", "vcf.gz", "bcf"])
@pytest.mark.parametrize(("gt", "expected"), [("0|2", "G"), ("2|1", "CG"), ("2/2", "G")])
def test_second_alt_is_resolved_from_the_full_allele_list(tmp_path, encoding, gt, expected):
    run = panel(
        tmp_path,
        [(105, "ACG", gt, 8)],
        encoding=encoding,
        samples="B,A",
        options=["--include-multiallelic", "--phased"],
    )
    assert run.exit_code == 0, (run.output, run.exception)
    assert [s[5] for _, s, _ in records(tmp_path / "out/input_swapped_alleles.fq")] == list(
        expected
    )


@pytest.mark.parametrize("encoding", ["vcf", "vcf.gz", "bcf"])
@pytest.mark.parametrize("flag", [[], ["--phased"]])
def test_unphased_multiallelic_het_fails_before_remapping(tmp_path, encoding, flag):
    run = panel(
        tmp_path,
        [(105, "ACG", "1/2", 8)],
        encoding=encoding,
        options=["--include-multiallelic", *flag],
    )
    output = plain_output(run)
    assert run.exit_code == 2, output
    assert "chr1:106" in output and "sample A" in output
    assert not list((tmp_path / "out").glob("*.fq"))


def test_block_combinations_are_capped_after_removing_original(tmp_path):
    rows = [(i, "AC", "1|0", i) for i in (105, 110, 115)]
    run = panel(tmp_path, rows, options=["--max-seqs", "2"])
    assert run.exit_code == 0, run.output
    found = [s[5:16:5] for _, s, _ in records(tmp_path / "out/input_swapped_alleles.fq")]
    assert found == ["".join(s) for s in product("AC", repeat=3)][1:3]


@pytest.mark.parametrize(
    ("gt", "phased", "alt", "expected"),
    [
        ((0, 2), True, "C,G", "G"),
        ((1, 2), False, "C,G", None),
        ((0, 2), True, "AT,G", "G"),
        ((0, 2), True, "C,*", None),
        ((0, 2), True, "*,G", "G"),
    ],
)
def test_multiallelic_pgen_phase_and_allele_number(tmp_path, gt, phased, alt, expected):
    import numpy as np

    pgenlib = pytest.importorskip("pgenlib")
    bam, _ = inputs(tmp_path, [])
    pgen = tmp_path / "panel.pgen"
    pgen.with_suffix(".psam").write_text("#IID\nA\nB\n")
    pgen.with_suffix(".pvar").write_text(f"#CHROM\tPOS\tID\tREF\tALT\nchr1\t106\t.\tA\t{alt}\n")
    with pgenlib.PgenWriter(
        bytes(pgen), 2, variant_ct=1, allele_ct_limit=3, hardcall_phase_present=True
    ) as writer:
        writer.append_alleles(np.array([*gt, 0, 0], dtype=np.int32), all_phased=phased, allele_ct=3)
    run = CLI_RUNNER.invoke(
        app,
        [
            "make-reads",
            bam,
            str(pgen),
            "--single",
            "--samples",
            "B,A",
            "--phased",
            "--include-multiallelic",
            "--outdir",
            str(tmp_path / "out"),
        ],
    )
    if expected is not None:
        assert run.exit_code == 0, (run.output, run.exception)
        assert [s[5] for _, s, _ in records(tmp_path / "out/input_swapped_alleles.fq")] == [
            expected
        ]
    else:
        output = plain_output(run)
        assert run.exit_code == 2, output
        assert "chr1:106" in output and "sample A" in output


@pytest.mark.parametrize("paired", [False, True])
@pytest.mark.parametrize("alleles,gt", [("AC", "0|1"), ("ACG", "0|2")])
def test_deleted_snv_cannot_replace_flanking_bases(tmp_path, paired, alleles, gt):
    run = panel(
        tmp_path,
        [(105, alleles, gt, 7)],
        paired=paired,
        gap=True,
        options=["--include-multiallelic"],
    )
    assert run.exit_code == 0, (run.output, run.exception)
    suffixes = ["_r1", "_r2"] if paired else [""]
    for suffix in suffixes:
        assert not records(tmp_path / f"out/input_swapped_alleles{suffix}.fq")


def test_plain_vcf_can_discover_an_undeclared_contig(tmp_path):
    # Exercise the native reader in a subprocess so a header regression cannot
    # terminate the rest of the test suite.
    vcf = tmp_path / "panel.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
        "chr1\t106\t.\tA\tC\t.\tPASS\t.\tGT\t0|1\t0/0\n"
    )
    subprocess.run(
        [
            sys.executable,
            "-c",
            "import wasp2_rust as w; w.multi_sample_snv_bed('panel.vcf', 'panel.bed', ['A','B'], True)",
        ],
        cwd=tmp_path,
        check=True,
    )
    assert (tmp_path / "panel.bed").read_text() == "chr1\t105\t106\tA\tC\t0|1\t0|0\n"


@pytest.mark.parametrize("encoding", ["vcf", "bcf"])
@pytest.mark.parametrize("alleles,gt", [(("A", "AT", "C"), "0|2"), (("A", "C", "*"), "0|1")])
def test_unselected_alternate_does_not_hide_snv(tmp_path, encoding, alleles, gt):
    run = panel(
        tmp_path, [(105, alleles, gt, None)], encoding=encoding, options=["--include-multiallelic"]
    )
    assert run.exit_code == 0, (run.output, run.exception)
    assert [s[5] for _, s, _ in records(tmp_path / "out/input_swapped_alleles.fq")] == ["C"]


def test_selected_non_snv_in_mixed_record_has_clear_error(tmp_path):
    run = panel(
        tmp_path, [(105, ("A", "C", "AT"), "1|2", None)], options=["--include-multiallelic"]
    )
    output = plain_output(run)
    assert run.exit_code == 2
    assert "SNV allele" in output and "chr1:106" in output


def test_case_only_reference_alternate_stays_in_keep_bam(tmp_path):
    run = panel(tmp_path, [(105, "Aa", "0|1", None)])
    assert run.exit_code == 0, (run.output, run.exception)
    with pysam.AlignmentFile(tmp_path / "out/input_keep.bam") as bam:
        assert [r.query_name for r in bam] == ["fragment"]


@pytest.mark.parametrize("samples", ["A,B", "B,A"])
def test_two_heterozygous_donors_have_independent_phase_blocks(tmp_path, samples):
    rows = [(105, "AC", "0|1", 1), (110, "AC", "0|1", 1), (115, "AC", "0|1", 2)]
    b = {105: ((0, 1), 1), 110: ((0, 1), 2), 115: ((0, 1), 2)}
    run = panel(tmp_path, rows, samples=samples, donor_b=b)
    assert run.exit_code == 0, (run.output, run.exception)
    found = [s[5:16:5] for _, s, _ in records(tmp_path / "out/input_swapped_alleles.fq")]
    assert found == ["AAC", "ACC", "CAA", "CCA", "CCC"]


def test_duplicate_calls_with_conflicting_phase_sets_are_rejected(tmp_path):
    run = panel(tmp_path, [(105, "AC", "0|1", 1), (105, "AC", "0|1", 2)])
    output = plain_output(run)
    assert run.exit_code == 2, output
    assert "chr1:106" in output


@pytest.mark.parametrize("encoding", ["vcf", "vcf.gz", "bcf", "pgen"])
@pytest.mark.parametrize("other", [(2, 2), (None, None)])
def test_invariant_mixed_site_before_snv(tmp_path, encoding, other):
    options = ["--phased", "--include-multiallelic"]
    if encoding == "pgen":
        import numpy as np

        pgenlib = pytest.importorskip("pgenlib")
        bam, _ = inputs(tmp_path, [])
        pgen = tmp_path / "panel.pgen"
        pgen.with_suffix(".psam").write_text("#IID\nA\nB\n")
        pgen.with_suffix(".pvar").write_text(
            "#CHROM\tPOS\tID\tREF\tALT\nchr1\t106\t.\tA\tC,AT\nchr1\t111\t.\tA\tC\n"
        )
        with pgenlib.PgenWriter(
            bytes(pgen), 2, variant_ct=2, allele_ct_limit=3, hardcall_phase_present=True
        ) as writer:
            b = [-9, -9] if other[0] is None else other
            writer.append_alleles(
                np.array([2, 2, *b], dtype=np.int32), all_phased=True, allele_ct=3
            )
            writer.append_alleles(
                np.array([0, 1, 0, 0], dtype=np.int32), all_phased=True, allele_ct=2
            )
        run = CliRunner().invoke(
            app,
            [
                "make-reads",
                bam,
                str(pgen),
                "--single",
                "--samples",
                "A,B",
                "--outdir",
                str(tmp_path / "out"),
                *options,
            ],
        )
    else:
        run = panel(
            tmp_path,
            [(105, ("A", "C", "AT"), "2/2", None), (110, ("A", "C"), "0|1", 7)],
            encoding=encoding,
            options=options,
            donor_b={105: (other, 7), 110: ((0, 0), 7)},
        )
    assert run.exit_code == 0, (run.output, run.exception)
    assert [s[5:11:5] for _, s, _ in records(tmp_path / "out/input_swapped_alleles.fq")] == ["AC"]
