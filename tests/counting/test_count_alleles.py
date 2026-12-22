import polars as pl
import pytest

from counting import count_alleles


def _variants() -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": ["chr1"],
            "pos": [10],
            "ref": ["A"],
            "alt": ["G"],
        }
    ).with_columns(pl.col("chrom").cast(pl.Categorical))


@pytest.mark.unit
def test_bulk_counting_fails_closed_on_chromosome_error(monkeypatch):
    monkeypatch.setattr(count_alleles, "RUST_AVAILABLE", True)

    def fail(*args, **kwargs):
        raise RuntimeError("counter failed")

    monkeypatch.setattr(count_alleles, "count_snp_alleles_rust", fail)
    with pytest.raises(RuntimeError, match="counter failed"):
        count_alleles.make_count_df("sample.bam", _variants())


@pytest.mark.unit
def test_bulk_counting_preserves_counts_above_uint16(monkeypatch):
    monkeypatch.setattr(count_alleles, "RUST_AVAILABLE", True)
    monkeypatch.setattr(
        count_alleles,
        "count_snp_alleles_rust",
        lambda *args, **kwargs: [("chr1", 10, 70_000, 80_000, 90_000)],
    )
    result = count_alleles.make_count_df("sample.bam", _variants())
    assert result.select("ref_count", "alt_count", "other_count").row(0) == (
        70_000,
        80_000,
        90_000,
    )
    assert result.schema["ref_count"] == pl.UInt32
    assert result.schema["alt_count"] == pl.UInt32
    assert result.schema["other_count"] == pl.UInt32


@pytest.mark.unit
def test_bulk_counting_rejects_multiple_alleles_at_one_position(monkeypatch):
    monkeypatch.setattr(count_alleles, "RUST_AVAILABLE", True)
    variants = pl.DataFrame(
        {
            "chrom": ["chr1", "chr1"],
            "pos": [10, 10],
            "ref": ["A", "A"],
            "alt": ["G", "T"],
        }
    ).with_columns(pl.col("chrom").cast(pl.Categorical))

    with pytest.raises(ValueError, match="biallelic positions only"):
        count_alleles.make_count_df("sample.bam", variants)


@pytest.mark.parametrize("form", ["comma", "file", "repeated"])
def test_bulk_cli_normalizes_sample_selection(tmp_path, monkeypatch, form):
    from typer.testing import CliRunner

    from counting import __main__ as cli

    sample_file = tmp_path / "samples.txt"
    sample_file.write_text(" sample1 \n\nsample2\n")
    options = {
        "comma": ["--sample", "sample1,sample2"],
        "file": ["--samples", str(sample_file)],
        "repeated": ["-s", "sample1", "-s", "sample2", "-s", "sample1"],
    }[form]
    captured = {}
    monkeypatch.setattr(cli, "run_count_variants", lambda **kwargs: captured.update(kwargs))
    result = CliRunner().invoke(cli.app, ["count-variants", "input.bam", "input.vcf", *options])
    assert result.exit_code == 0, result.exception
    assert captured["samples"] == ["sample1", "sample2"]


def test_sample_selection_programmatic_and_empty_inputs(tmp_path):
    from counting.run_counting import WaspCountFiles
    from wasp2.samples import normalize_names

    selected = WaspCountFiles("input.bam", "input.vcf", samples=["sample1,sample2", "sample1"])
    assert selected.samples == ["sample1", "sample2"]
    assert normalize_names(None) is None
    for empty in [[], "", " , "]:
        with pytest.raises(ValueError, match="No sample names"):
            normalize_names(empty)


def test_bulk_rejects_multiallelic_opt_in_before_input_io():
    from counting.run_counting import run_count_variants

    with pytest.raises(ValueError, match="--include-multiallelic is not supported"):
        run_count_variants("missing.bam", "missing.vcf", biallelic_only=False)


def test_combinatorics_count_variants_api_rejects_multiallelic_before_io():
    """DEF-05a: Python API run_combinatorics_count_variants rejects biallelic_only=False before I/O."""
    from wasp2.combinatorics_indels import run_combinatorics_count_variants

    with pytest.raises(ValueError, match="--include-multiallelic is not supported"):
        run_combinatorics_count_variants(
            bam_file="missing.bam",
            variant_file="missing.vcf",
            reference="missing.fa",
            variants_mode="indel",
            biallelic_only=False,
        )


@pytest.mark.parametrize(
    ("mode", "certified"),
    [
        ("snv", False),
        ("indel", False),
        ("indel", True),
        ("joint", True),
    ],
)
def test_bulk_count_variants_rejects_include_multiallelic_all_modes(
    tmp_path, mode, certified
):
    """DEF-05a: bulk count-variants rejects --include-multiallelic with rc=2 across all modes."""
    import json
    import pysam
    from typer.testing import CliRunner

    from counting.__main__ import app as count_app
    from wasp2.combinatorics_indels import (
        BAM_HEADER_PROVENANCE_PREFIX,
        SCHEMA_COMBINATORICS_BUNDLE_V1,
        sha256_file,
    )

    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\n" + "ACGT" * 50 + "\n", encoding="ascii")
    pysam.faidx(str(ref))
    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=200>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        "chr1\t50\t.\tC\tCA\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )
    bam = tmp_path / "sample.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 200}]}
    if certified:
        prov = {
            "schema": SCHEMA_COMBINATORICS_BUNDLE_V1,
            "variants_mode": mode,
            "indel_constructor": "twin5p",
            "indel_background_policy": "marginalized",
            "max_indel_len": 20,
            "sample": "S1",
            "reference_sha256": sha256_file(ref),
            "variant_sha256": sha256_file(vcf),
            "mask_snvs_bed_sha256": None,
            "emit_haplotype_inferred": False,
        }
        header["CO"] = [f"{BAM_HEADER_PROVENANCE_PREFIX}{json.dumps(prov, separators=(',', ':'))}"]
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out_bam:
        pass
    pysam.index(str(bam))

    out = tmp_path / f"counts_{mode}_{certified}.tsv"
    args = [
        "count-variants",
        str(bam),
        str(vcf),
        "--variants",
        mode,
        "--samples",
        "S1",
        "--include-multiallelic",
        "-o",
        str(out),
    ]
    if mode != "snv":
        args.extend(["--reference", str(ref)])
    res = CliRunner().invoke(count_app, args)
    assert res.exit_code == 2, (res.output, res.exception)
    assert "biallelic" in res.output.lower()
    assert not out.exists()
