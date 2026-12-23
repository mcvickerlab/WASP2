"""Compare the same public inputs across installed interfaces, aliases and repeats."""

import json
from pathlib import Path

import pysam
import pytest
from typer.testing import CliRunner

from counting.__main__ import app as count_app
from counting.run_counting import run_count_variants
from mapping.__main__ import app as map_app
from mapping.run_mapping import run_make_remap_reads
from tests.counting.test_context_cli import FOCAL, REF, SEQ, count, table, vcf, write_bam
from tests.mapping.test_single_sample_snv_phase import inputs, records
from tests.test_rust_python_counting_parity import (
    parse_het_variants_from_vcf,
    python_count_snp_alleles,
)


def test_paired_fastq_compatibility(tmp_path):
    sites = [(105, True, 17), (112, True, 17), (116, False, None), (130, True, 23)]
    bam, variants = inputs(tmp_path, sites, paired=True)

    def read_output(out):
        receipt = json.loads((out / "input_wasp_data_files.json").read_text())
        assert receipt["phase_policy"] == "auto"
        assert receipt["remap_emitted_fastq_records"] == 14
        mates = [records(receipt[key]) for key in ("remap_fq1", "remap_fq2")]
        pairs = list(zip(*mates, strict=True))
        assert len(pairs) == 7
        return pairs, receipt["phase_telemetry"]

    api = tmp_path / "api"
    run_make_remap_reads(bam, variants, samples=["donor"], is_paired=True, out_dir=str(api))
    expected = read_output(api)
    for label, threads in (("long", 1), ("alias", 1), ("parallel", 4), ("repeat", 4)):
        out = tmp_path / label
        args = ["make-reads", bam, variants, "--paired", "--threads", str(threads)]
        if label == "alias":
            args += ["-s", "donor", "-o", str(out), "--snps-only"]
        else:
            args += ["--samples", "donor", "--outdir", str(out), "--variants", "snv"]
        result = CliRunner().invoke(map_app, args)
        assert result.exit_code == 0, (result.output, result.exception)
        # Preserve both mate identities, multiplicity, order, sequences and base qualities.
        assert read_output(out) == expected


def test_bulk_snv_compatibility(tmp_path, monkeypatch):
    data = Path(__file__).parent / "shared_data"
    bam = str(data / "sample1.bam")
    variants = str(data / "variants.vcf.gz")
    sites = parse_het_variants_from_vcf(variants, "sample1")
    archived = [
        tuple(row)
        for chrom, snps in sites.items()
        for row in python_count_snp_alleles(bam, chrom, snps)
    ]
    assert len(archived) == 26

    api = tmp_path / "api.tsv"
    monkeypatch.setenv("WASP2_RUST_THREADS", "1")
    run_count_variants(bam, variants, samples=["sample1"], out_file=str(api))
    expected = table(api)
    fields = ("pos", "ref_count", "alt_count", "other_count")
    assert [(r["chrom"], *(int(r[k]) for k in fields)) for r in expected] == archived
    for label, threads in (("long", 1), ("alias", 1), ("parallel", 4), ("repeat", 4)):
        monkeypatch.setenv("WASP2_RUST_THREADS", str(threads))
        out = tmp_path / f"{label}.tsv"
        args = ["count-variants", bam, variants]
        if label == "alias":
            args += ["-s", "sample1", "-o", str(out)]
        else:
            args += ["--samples", "sample1", "--out_file", str(out), "--variants", "snv"]
        result = CliRunner().invoke(count_app, args)
        assert result.exit_code == 0, (result.output, result.exception)
        assert table(out) == expected


@pytest.mark.parametrize("case", ["empty-panel", "missing-genotype", "truncated-bam"])
def test_incomplete_and_empty_inputs(tmp_path, case):
    ref = tmp_path / "ref.fa"
    ref.write_text(">chrT\n" + SEQ.ljust(250, "A") + "\n")
    pysam.faidx(str(ref))
    bam = tmp_path / "reads.bam"
    write_bam(bam, [("ref", "A", REF, "49M", 0)])
    targets = [FOCAL]
    if case == "empty-panel":
        targets = []
    elif case == "missing-genotype":
        targets = [(*FOCAL[:3], "./.")]
    else:
        # Remove the trailing empty 28-byte BGZF block from the generated BAM.
        bam.write_bytes(bam.read_bytes()[:-28])
    panel = vcf(tmp_path / "targets.vcf", targets)
    out = tmp_path / "counts.tsv"
    result = count((bam, panel, ref), out)
    assert result.exit_code == 2, (result.output, result.exception)
    assert not out.exists()
    if case == "truncated-bam":
        assert "truncated" in result.output.lower()
    else:
        assert "No eligible targets" in result.output
        evidence = table(f"{out}.evidence.tsv")
        if case == "empty-panel":
            assert evidence == []
        else:
            assert [(r["pos"], r["status"]) for r in evidence] == [
                (str(FOCAL[0]), "missing or invalid target genotype")
            ]
