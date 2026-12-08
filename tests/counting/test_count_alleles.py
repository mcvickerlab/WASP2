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
