"""Explicit mapping phase requests must be honored or rejected before remapping."""

import json
import random
import re

import pysam
import pytest
from typer.testing import CliRunner

from mapping.__main__ import app

CLI_RUNNER = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})


def plain_output(result) -> str:
    return re.sub(r"\x1b\[[0-9;]*m", "", result.output)


def inputs(root, indel_gt="0|1", snv_gt="1|0", second_gt="0/1"):
    seq = "".join(random.Random(17).choices("ACGT", k=1000))
    ref = root / "ref.fa"
    ref.write_text(f">chr1\n{seq}\n")
    pysam.faidx(str(ref))
    vcf = root / "donor.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
        f"chr1\t501\t.\t{seq[500]}\t{seq[500]}GG\t.\tPASS\t.\tGT\t{indel_gt}\t0/1\n"
        f"chr1\t510\t.\t{seq[509]}\t{'C' if seq[509] == 'A' else 'A'}\t.\tPASS\t.\tGT\t{snv_gt}\t{second_gt}\n"
    )
    bam = root / "reads.bam"
    with pysam.AlignmentFile(str(bam), "wb", header={"SQ": [{"SN": "chr1", "LN": 1000}]}) as out:
        read = pysam.AlignedSegment(out.header)
        read.query_name = "read"
        read.query_sequence = seq[450:550]
        read.query_qualities = [35] * 100
        read.reference_id = 0
        read.reference_start = 450
        read.cigarstring = "100M"
        read.mapping_quality = 60
        out.write(read)
    pysam.index(str(bam))
    return ["make-reads", str(bam), str(vcf), "--single", "--outdir", str(root / "out")]


def indel_args(root, mode, **kwargs):
    return [
        *inputs(root, **kwargs),
        "--samples",
        "A",
        "--variants",
        mode,
        "--reference",
        str(root / "ref.fa"),
        "--bam-unclipped-fallback",
    ]


@pytest.mark.parametrize("mode", ["indel", "joint"])
@pytest.mark.parametrize(
    ("kwargs", "position"), [({"indel_gt": "1/0"}, 501), ({"snv_gt": "0/1"}, 510)]
)
def test_phased_rejects_unphased_focal_or_background_before_replacing_state(
    tmp_path, mode, kwargs, position
):
    marker = tmp_path / "out/combinatorics_indels_state/previous"
    marker.parent.mkdir(parents=True)
    marker.write_text("saved")
    result = CLI_RUNNER.invoke(app, [*indel_args(tmp_path, mode, **kwargs), "--phased"])
    output = plain_output(result)
    assert result.exit_code == 2, output
    assert "--phased" in output and f"chr1:{position}" in output
    assert marker.read_text() == "saved"


@pytest.mark.parametrize("mode", ["indel", "joint"])
def test_forced_unphased_rejected_before_opening_inputs(mode):
    result = CLI_RUNNER.invoke(
        app, ["make-reads", "missing.bam", "missing.vcf", "--variants", mode, "--unphased"]
    )
    output = plain_output(result)
    assert result.exit_code == 2
    assert "--unphased" in output and "unsupported" in output


@pytest.mark.parametrize("mode", ["indel", "joint"])
@pytest.mark.parametrize(("flag", "gt"), [([], "0/1"), (["--phased"], "1|0")])
def test_phase_policy_applies_only_to_selected_donor(tmp_path, mode, flag, gt):
    args = indel_args(tmp_path, mode, indel_gt=gt, snv_gt="1/1")
    result = CliRunner().invoke(app, [*args, *flag])
    assert result.exit_code == 0, (result.output, result.exception)
    bundle = json.loads((tmp_path / "out/reads_wasp_data_files.json").read_text())
    assert bundle["phase_policy"] == ("phased" if flag else "auto")
    assert bundle["sample"] == "A"


@pytest.mark.parametrize("flag", ["--phased", "--unphased"])
def test_multisample_snv_phase_not_silently_ignored(tmp_path, flag):
    result = CLI_RUNNER.invoke(app, [*inputs(tmp_path), "--samples", "A,B", flag])
    output = plain_output(result)
    assert result.exit_code == 2, (output, result.exception)
    if flag == "--phased":
        assert "chr1:510" in output and "sample B" in output
    else:
        assert "Unphased multi-sample" in output


@pytest.mark.parametrize(
    ("samples", "flag", "policy"),
    [("A", "--phased", "phased"), ("A", "--unphased", "unphased"), ("A,B", "--phased", "phased")],
)
def test_supported_snv_policy_receipts(tmp_path, samples, flag, policy):
    args = [*inputs(tmp_path, second_gt="0|1"), "--samples", samples, flag]
    result = CliRunner().invoke(app, args)
    assert result.exit_code == 0, (result.output, result.exception)
    bundle = json.loads((tmp_path / "out/reads_wasp_data_files.json").read_text())
    assert bundle["phase_policy"] == policy


@pytest.mark.parametrize("flag", [[], ["--phased"]])
def test_opposing_homozygotes_generate_the_same_swap(tmp_path, flag):
    swaps = []
    for separator, name in [("/", "slash"), ("|", "pipe")]:
        root = tmp_path / name
        root.mkdir()
        args = inputs(root, snv_gt=f"0{separator}0", second_gt=f"1{separator}1")
        original = (root / "donor.vcf").read_bytes()
        result = CliRunner().invoke(app, [*args, "--samples", "A,B", *flag])
        assert result.exit_code == 0, (result.output, result.exception)
        assert (root / "donor.vcf").read_bytes() == original
        with pysam.FastxFile(str(root / "out/reads_swapped_alleles.fq")) as reads:
            swaps.append([read.sequence for read in reads])
    assert [len(group) for group in swaps] == [1, 1]
    assert swaps[0] == swaps[1]
    assert swaps[0][0][59] == "A"


@pytest.mark.parametrize("mode", ["snv", "indel", "joint"])
def test_zero_swaps_with_eligible_sites_are_reported(tmp_path, mode):
    if mode == "snv":
        args = [*inputs(tmp_path), "--samples", "A"]
    else:
        args = indel_args(tmp_path, mode)
    # Keep an eligible target but move the sole alignment away from it.
    bam = tmp_path / "reads.bam"
    with pysam.AlignmentFile(str(bam)) as original:
        read = next(original)
        header = original.header
    read.reference_start = 50
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        out.write(read)
    pysam.index(str(bam))
    result = CLI_RUNNER.invoke(app, args)
    output = plain_output(result)
    assert result.exit_code == 0, (output, result.exception)
    assert "No swapped reads" in output
    assert "overlap" in output


def test_auto_validates_the_selected_snvs_instead_of_a_prefix(tmp_path):
    args = inputs(tmp_path, second_gt="0/1")
    vcf = tmp_path / "donor.vcf"
    markers = "".join(f"chr1\t{i}\t.\tA\tG\t.\tPASS\t.\tGT\t0|0\t0|0\n" for i in range(1, 102))
    vcf.write_text(vcf.read_text().replace("chr1\t501", markers + "chr1\t501"))
    result = CLI_RUNNER.invoke(app, [*args, "--samples", "A,B"])
    output = plain_output(result)
    assert result.exit_code == 2
    assert "chr1:510" in output and "sample B" in output


@pytest.mark.parametrize("order", ["A,B", "B,A"])
def test_pgen_opposing_homozygotes_are_mapping_candidates(tmp_path, order):
    pgenlib = pytest.importorskip("pgenlib")
    import numpy as np

    args = inputs(tmp_path)
    path = tmp_path / "donor.pgen"
    fields = (tmp_path / "donor.vcf").read_text().splitlines()[-1].split()
    path.with_suffix(".psam").write_text("#IID\nA\nB\n")
    path.with_suffix(".pvar").write_text(
        "#CHROM\tPOS\tID\tREF\tALT\n" + "\t".join(fields[:5]) + "\n"
    )
    with pgenlib.PgenWriter(bytes(path), 2, variant_ct=1, hardcall_phase_present=True) as writer:
        writer.append_alleles(np.array([0, 0, 1, 1], dtype=np.int32), all_phased=False)
    args[2] = str(path)
    result = CliRunner().invoke(app, [*args, "--samples", order])
    assert result.exit_code == 0, (result.output, result.exception)
    with pysam.FastxFile(str(tmp_path / "out/reads_swapped_alleles.fq")) as reads:
        assert [read.sequence[59] for read in reads] == [fields[4]]


@pytest.mark.parametrize("gt", ["./.", ".|.", "0|."])
def test_missing_donor_does_not_supply_a_reference_allele(tmp_path, gt):
    args = inputs(tmp_path, snv_gt="1/1", second_gt=gt)
    result = CliRunner().invoke(app, [*args, "--samples", "A,B"])
    assert result.exit_code == 0, (result.output, result.exception)
    with pysam.FastxFile(str(tmp_path / "out/reads_swapped_alleles.fq")) as reads:
        assert list(reads) == []


@pytest.mark.parametrize("encoding", ["vcf", "pgen"])
@pytest.mark.parametrize("second", ["0|0", "0|1"])
def test_multisample_swap_preserves_all_overlapping_sites(tmp_path, encoding, second):
    args = inputs(tmp_path)
    with pysam.FastaFile(str(tmp_path / "ref.fa")) as fasta:
        ref = fasta.fetch("chr1")
    path = tmp_path / f"donor.{encoding}"
    sites = [(510, "0|0"), (515, second)]
    lines = [f"chr1\t{p}\t.\t{ref[p - 1]}\tA" for p, _ in sites]
    if encoding == "pgen":
        pgenlib = pytest.importorskip("pgenlib")
        import numpy as np

        path.with_suffix(".psam").write_text("#IID\nA\nB\n")
        path.with_suffix(".pvar").write_text(
            "#CHROM\tPOS\tID\tREF\tALT\n" + "\n".join(lines) + "\n"
        )
        with pgenlib.PgenWriter(
            bytes(path), 2, variant_ct=2, hardcall_phase_present=True
        ) as writer:
            for _, gt in sites:
                writer.append_alleles(
                    np.array([0, int(gt[-1]), 1, 1], dtype=np.int32), all_phased=True
                )
    else:
        header = "".join(
            line + "\n" for line in path.read_text().splitlines() if line.startswith("#")
        )
        path.write_text(
            header
            + "".join(
                f"{line}\t.\tPASS\t.\tGT\t{gt}\t1|1\n"
                for line, (_, gt) in zip(lines, sites, strict=True)
            )
        )
    args[2] = str(path)
    result = CliRunner().invoke(app, [*args, "--samples", "B,A"])
    assert result.exit_code == 0, (result.output, result.exception)
    with pysam.FastxFile(str(tmp_path / "out/reads_swapped_alleles.fq")) as reads:
        observed = sorted((r.sequence[59], r.sequence[64]) for r in reads)
    expected = [("A", "A")]
    if second == "0|1":
        expected.append((ref[509], "A"))
    assert observed == sorted(expected)


@pytest.mark.parametrize("alt", ["A", "C"])
def test_split_sites_are_not_applied_twice(tmp_path, alt):
    args = inputs(tmp_path, snv_gt="0|1", second_gt="0|0")
    vcf = tmp_path / "donor.vcf"
    row = vcf.read_text().splitlines()[-1]
    if alt != "A":
        row = f"chr1\t510\t.\tT\t{alt}\t.\tPASS\t.\tGT\t0|0\t0|1"
    vcf.write_text(vcf.read_text() + row + "\n")
    result = CliRunner().invoke(app, [*args, "--samples", "A,B"])
    assert result.exit_code == 0, (result.output, result.exception)
    with pysam.FastxFile(str(tmp_path / "out/reads_swapped_alleles.fq")) as reads:
        assert [read.sequence[59] for read in reads] == (["A"] if alt == "A" else [])


@pytest.mark.parametrize("flag", [[], ["--phased"]])
@pytest.mark.parametrize(
    ("sites", "cap", "expected"),
    [
        ([(510, "A", "0/0", "1/1")], 1, ["AG"]),
        ([(510, "A", "0|0", "1|1"), (515, "A", "0|1", "1|1")], 1, ["AA"]),
        ([(510, "A", "0|0", "1|1"), (515, "A", "0|1", "1|1")], 2, ["AA", "TA"]),
        # The original sorts before the alternate, so sorting alone cannot fix this case.
        ([(515, "T", "0|0", "1|1")], 1, ["TT"]),
    ],
)
def test_multisample_cap_counts_only_swaps_in_either_donor_order(
    tmp_path, flag, sites, cap, expected
):
    results = []
    for order in ("A,B", "B,A"):
        root = tmp_path / order
        root.mkdir()
        args = inputs(root)
        vcf = root / "donor.vcf"
        header = "".join(
            line + "\n" for line in vcf.read_text().splitlines() if line.startswith("#")
        )
        with pysam.FastaFile(str(root / "ref.fa")) as fasta:
            ref = fasta.fetch("chr1")
        vcf.write_text(
            header
            + "".join(
                f"chr1\t{p}\t.\t{ref[p - 1]}\t{alt}\t.\tPASS\t.\tGT\t{a}\t{b}\n"
                for p, alt, a, b in sites
            )
        )
        result = CliRunner().invoke(app, [*args, "--samples", order, "--max-seqs", str(cap), *flag])
        assert result.exit_code == 0, (result.output, result.exception)
        fastq = root / "out/reads_swapped_alleles.fq"
        with pysam.FastxFile(str(fastq)) as reads:
            assert [r.sequence[59] + r.sequence[64] for r in reads] == expected
        results.append(fastq.read_bytes())
    assert results[0] == results[1]


@pytest.mark.parametrize("first,second", [("0|1", "1|0"), ("1|0", "0|1")])
def test_multisample_rejects_conflicting_duplicates_in_either_order(tmp_path, first, second):
    args = inputs(tmp_path, snv_gt=first, second_gt="0|0")
    vcf = tmp_path / "donor.vcf"
    vcf.write_text(
        vcf.read_text()
        + f"chr1\t510\t.\tT\tA\t.\tPASS\t.\tGT\t{second}\t0|0\n"
        + "chr1\t515\t.\tG\tA\t.\tPASS\t.\tGT\t0|1\t0|0\n"
    )
    result = CLI_RUNNER.invoke(app, [*args, "--samples", "A,B"])
    output = plain_output(result)
    assert result.exit_code == 2, (output, result.exception)
    assert "Conflicting genotypes" in output and "chr1:510" in output
    assert not (tmp_path / "out/reads_swapped_alleles.fq").exists()


# ---------------------------------------------------------------------------
# DEF-07: --variants joint must fail closed on unphased het SNVs
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("snv_gt", ["0/1", "1/0"])
def test_parse_vcf_joint_rejects_unphased_het_snvs(tmp_path, snv_gt):
    from wasp2.combinatorics_indels import parse_vcf_for_combinatorics, validate_reference_fasta

    inputs(tmp_path, indel_gt="0|1", snv_gt=snv_gt, second_gt="0/1")
    ref_path, contig_lengths = validate_reference_fasta(str(tmp_path / "ref.fa"))
    vcf = tmp_path / "donor.vcf"

    # --variants joint must fail closed on unphased het SNVs
    with pytest.raises(ValueError, match=r"--variants joint requires phased heterozygous SNVs"):
        parse_vcf_for_combinatorics(
            variant_file=vcf,
            ref_path=ref_path,
            contig_lengths=contig_lengths,
            selected_sample="A",
            max_indel_len=20,
            variants_mode="joint",
        )

    # --variants indel still accepts unphased het SNVs as background
    parsed_indel = parse_vcf_for_combinatorics(
        variant_file=vcf,
        ref_path=ref_path,
        contig_lengths=contig_lengths,
        selected_sample="A",
        max_indel_len=20,
        variants_mode="indel",
    )
    assert len(parsed_indel["focal_indels"]) == 1

    # Masked unphased het SNV is exempt in --variants joint
    parsed_masked = parse_vcf_for_combinatorics(
        variant_file=vcf,
        ref_path=ref_path,
        contig_lengths=contig_lengths,
        selected_sample="A",
        max_indel_len=20,
        variants_mode="joint",
        masked_snv_positions={("chr1", 509)},
    )
    assert len(parsed_masked["focal_indels"]) == 1
    assert parsed_masked["phased_het_snvs"] == []


@pytest.mark.parametrize("regime", ["all_unphased", "mixed_phased_and_unphased"])
def test_make_reads_joint_auto_rejects_unphased_and_mixed_snvs(tmp_path, regime):
    args = indel_args(tmp_path, "joint", indel_gt="0|1", snv_gt="0/1")
    if regime == "mixed_phased_and_unphased":
        vcf = tmp_path / "donor.vcf"
        with pysam.FastaFile(str(tmp_path / "ref.fa")) as fasta:
            ref = fasta.fetch("chr1")
        extra_alt = "G" if ref[519] != "G" else "T"
        vcf.write_text(
            vcf.read_text() + f"chr1\t520\t.\t{ref[519]}\t{extra_alt}\t.\tPASS\t.\tGT\t0|1\t0/1\n"
        )

    marker = tmp_path / "out/combinatorics_indels_state/previous"
    marker.parent.mkdir(parents=True)
    marker.write_text("saved")

    result = CLI_RUNNER.invoke(app, args)
    output = plain_output(result)
    assert result.exit_code == 2, (output, result.exception)
    assert "--variants joint requires phased heterozygous SNVs" in output
    assert "chr1:510" in output and "sample A" in output
    assert marker.read_text() == "saved"


def test_make_reads_joint_auto_accepts_ps_block_phased_snvs(tmp_path):
    args = indel_args(tmp_path, "joint", indel_gt="0|1", snv_gt="1|0")
    vcf = tmp_path / "donor.vcf"
    with pysam.FastaFile(str(tmp_path / "ref.fa")) as fasta:
        ref = fasta.fetch("chr1")
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n"
        f"chr1\t501\t.\t{ref[500]}\t{ref[500]}GG\t.\tPASS\t.\tGT:PS\t0|1:100\t0/1:.\n"
        f"chr1\t510\t.\t{ref[509]}\t{'C' if ref[509] == 'A' else 'A'}\t.\tPASS\t.\tGT:PS\t1|0:200\t0/1:.\n"
    )
    result = CLI_RUNNER.invoke(app, args)
    assert result.exit_code == 0, (plain_output(result), result.exception)
    bundle = json.loads((tmp_path / "out/reads_wasp_data_files.json").read_text())
    assert len(bundle["focal_indels"]) == 1
    assert len(bundle["cluster_focal_snvs"]) == 1
