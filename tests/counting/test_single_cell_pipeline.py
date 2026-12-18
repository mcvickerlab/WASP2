"""Single-cell counting and command execution against independent Python inputs."""

import ast
import contextlib
import io
import subprocess
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import pysam
import pytest
from scripts.compare_archive_analysis import compare_frames, load_archive, single_cell_counts
from typer.testing import CliRunner

import counting.count_alleles_sc as sc_counter
from analysis.__main__ import app as analysis_app
from counting.__main__ import app as count_app
from counting.count_alleles_sc import CountStatsSC, _sparse_from_counts, count_bc_snp_alleles
from counting.run_counting_sc import WaspCountSC


@pytest.mark.parametrize("command", ["find-imbalance-sc", "compare-imbalance"])
@pytest.mark.parametrize("selection", ["comma", "file", "repeated"])
def test_group_selection_forms(tmp_path, synthetic_count_bundle, command, selection):
    bam, vcf, barcodes, mapping, features, _ = synthetic_count_bundle
    counts = tmp_path / "counts.h5ad"
    runner = CliRunner()
    counted = runner.invoke(
        count_app,
        [
            "count-variants-sc",
            str(bam),
            str(vcf),
            str(barcodes),
            "--samples",
            "sample1",
            "--feature",
            str(features),
            "-o",
            str(counts),
        ],
    )
    assert counted.exit_code == 0, counted.output
    group_file = tmp_path / "selection.txt"
    group_file.write_text("A\nB\n")
    options = {
        "comma": ["--groups", "A,B"],
        "file": ["--groups", str(group_file)],
        "repeated": ["--groups", "A", "--groups", "B"],
    }[selection]
    result = runner.invoke(
        analysis_app,
        [
            command,
            str(counts),
            str(mapping),
            *options,
            "--min_count",
            "0",
            "-o",
            str(tmp_path / "selected.tsv"),
        ],
    )
    assert result.exit_code == 0, result.output
    assert list(tmp_path.glob("selected_*.tsv"))


@pytest.mark.parametrize("content", ["cell0\ncell0\n", "cell0\n\n", ""])
def test_invalid_barcode_whitelist_fails(tmp_path, synthetic_count_bundle, content):
    bam, vcf, barcodes, _mapping, features, _ = synthetic_count_bundle
    barcodes.write_text(content)
    counts = tmp_path / "invalid.h5ad"
    result = CliRunner().invoke(
        count_app,
        [
            "count-variants-sc",
            str(bam),
            str(vcf),
            str(barcodes),
            "--samples",
            "sample1",
            "--feature",
            str(features),
            "-o",
            str(counts),
        ],
    )
    assert result.exit_code != 0
    assert "Barcode whitelist" in str(result.exception)
    assert not counts.exists()


@pytest.mark.parametrize("mode", ["empty-intersection", "multiallelic"])
def test_unsupported_count_inputs_fail_without_h5ad(tmp_path, synthetic_count_bundle, mode):
    bam, vcf, barcodes, _mapping, features, _ = synthetic_count_bundle
    if mode == "empty-intersection":
        features.write_text("chr1\t800\t900\tempty\n")
    output = tmp_path / "unsupported.h5ad"
    arguments = [
        "count-variants-sc",
        str(bam),
        str(vcf),
        str(barcodes),
        "--samples",
        "sample1",
        "--feature",
        str(features),
        "-o",
        str(output),
    ]
    if mode == "multiallelic":
        arguments.append("--include-multiallelic")
    result = CliRunner().invoke(count_app, arguments)
    assert result.exit_code != 0
    message = "No variants survived" if mode == "empty-intersection" else "biallelic"
    assert message in str(result.exception)
    assert not output.exists()


ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = "41354fc087404ba1fa99542803ee9cb9b7e0e6bf"


def archive_counter():
    namespace = {"bisect_left": bisect_left}
    for path, name in [
        ("src/counting/count_alleles.py", "find_read_aln_pos"),
        ("src/counting/count_alleles_sc.py", "count_bc_snp_alleles"),
    ]:
        source = subprocess.check_output(["git", "show", f"{ARCHIVE}:{path}"], cwd=ROOT)
        tree = ast.parse(source)
        function = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)
        exec(compile(ast.Module(body=[function], type_ignores=[]), path, "exec"), namespace)
    return namespace["count_bc_snp_alleles"]


@pytest.mark.rust
@pytest.mark.parametrize(
    "scenario",
    ["overlap", "paired", "cross_cell", "deletion", "skip", "barcodes", "missing_sequence"],
)
@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("threads", [1, 4])
def test_three_way_single_cell_counting(tmp_path, scenario, reverse, threads):
    import wasp2_rust

    bam_path = tmp_path / "reads.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": c, "LN": 1000} for c in ["chr1", "chr2"]],
    }
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        for chrom in [0, 1]:
            for i in range(6):
                read = pysam.AlignedSegment(out.header)
                read.query_name = (
                    "pair" if scenario in ("paired", "cross_cell") and i < 2 else f"read{i}"
                )
                read.reference_id, read.reference_start = chrom, 90 + i
                read.mapping_quality, read.flag = 60, 0
                if scenario in ("paired", "cross_cell") and i < 2:
                    read.flag = 65 if i == 0 else 129
                    read.next_reference_id = chrom
                    read.next_reference_start = 91 if i == 0 else 90
                read.cigarstring = {"deletion": "10M1D10M", "skip": "10M1N10M"}.get(scenario, "30M")
                length = 20 if scenario in ["deletion", "skip"] else 30
                read.query_sequence = ("A" if i % 2 == 0 else "G") * length
                if scenario == "missing_sequence" and i == 0:
                    read.query_sequence = None
                if scenario != "barcodes" or i != 0:
                    read.set_tag(
                        "CB", "unknown" if scenario == "barcodes" and i == 1 else ["A", "B"][i % 2]
                    )
                if scenario == "paired" and i < 2:
                    read.set_tag("CB", "A")
                out.write(read)
    pysam.index(str(bam_path))
    snps = [(0, 101, "A", "G"), (1, 111, "A", "G")]
    if reverse:
        snps.reverse()
    barcodes = {"A": 0, "B": 1}
    expected = []
    for counter in [archive_counter(), count_bc_snp_alleles]:
        counts = CountStatsSC()
        with pysam.AlignmentFile(str(bam_path), "rb") as bam:
            for chrom_index, chrom in enumerate(["chr1", "chr2"]):
                chromosome_snps = [
                    (idx + 2 * chrom_index, pos, ref, alt) for idx, pos, ref, alt in snps
                ]
                counter(bam, barcodes, chrom, iter(chromosome_snps), counts)
        expected.append([dict(counts.ref_count), dict(counts.alt_count), dict(counts.other_count)])
    actual = [{}, {}, {}]
    regions = [
        (idx + 2 * chrom_index, chrom, pos, ref, alt)
        for chrom_index, chrom in enumerate(["chr1", "chr2"])
        for idx, pos, ref, alt in snps
    ]
    for snp, bc, ref, alt, other in wasp2_rust.BamCounterSC(str(bam_path)).count_bc_alleles(
        regions, barcodes, 0, threads
    ):
        for layer, value in zip(actual, [ref, alt, other], strict=True):
            if value:
                layer[snp, bc] = value
    if scenario == "paired":
        # The archive kept the first REF. Opposite mates now cancel at this
        # site and cannot vote again at the next site on either chromosome.
        first = snps[0][0]
        alt = {(first, 1): 2, (first + 2, 1): 2}
        assert expected[0] == [{(first, 0): 3, (first + 2, 0): 3}, alt, {}]
        assert expected[1] == actual == [{(first, 0): 2, (first + 2, 0): 2}, alt, {}]
    elif scenario == "cross_cell":
        # The archived fixture gave the two records different cell barcodes.
        # Its chromosome-wide name key dropped the first ALT vote in cell B.
        first = snps[0][0]
        ref = {(first, 0): 3, (first + 2, 0): 3}
        assert expected[0] == [ref, {(first, 1): 2, (first + 2, 1): 2}, {}]
        assert expected[1] == actual == [ref, {(first, 1): 3, (first + 2, 1): 3}, {}]
    else:
        assert expected[0] == expected[1] == actual


@pytest.mark.parametrize("value", [0, 65535, 65536, 70000, 2**32])
def test_sparse_counts_preserve_large_values_through_h5ad(tmp_path, value):
    counts = defaultdict(int, {(0, 0): value}) if value else defaultdict(int)
    matrix = _sparse_from_counts(counts, (1, 1))
    adata = ad.AnnData(X=matrix + matrix, layers={"ref": matrix, "alt": matrix})
    path = tmp_path / "counts.h5ad"
    adata.write_h5ad(path)
    restored = ad.read_h5ad(path)
    assert restored.layers["ref"][0, 0] == value
    assert restored.X[0, 0] == 2 * value


@pytest.mark.parametrize("form", ["string", "list", "mixed", "file", "file_list"])
def test_sample_arguments_normalize_consistently(tmp_path, form):
    path = tmp_path / "samples.txt"
    path.write_text("sample1\n sample2 \n\n")
    samples = {
        "string": "sample1, sample2",
        "list": ["sample1", "sample2"],
        "mixed": ["sample1,sample2"],
        "file": str(path),
        "file_list": [str(path)],
    }[form]
    options = WaspCountSC("reads.bam", "variants.vcf", "barcodes.tsv", None, samples=samples)
    assert options.samples == ["sample1", "sample2"]


@pytest.fixture
def synthetic_count_bundle(tmp_path):
    historical = single_cell_counts()
    positions = [100 + 100 * i for i in range(6)]
    bam = tmp_path / "reads.bam"
    with pysam.AlignmentFile(
        str(bam),
        "wb",
        header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]},
    ) as out:
        for snp, pos in enumerate(positions):
            for cell in range(4):
                for allele, layer in [("A", "ref"), ("G", "alt")]:
                    for k in range(int(historical.layers[layer][snp, cell])):
                        read = pysam.AlignedSegment(out.header)
                        read.query_name = f"{snp}_{cell}_{allele}_{k}"
                        read.query_sequence, read.flag = allele, 0
                        read.reference_id, read.reference_start = 0, pos - 1
                        read.mapping_quality, read.cigarstring = 60, "1M"
                        read.set_tag("CB", f"cell{cell}")
                        out.write(read)
    pysam.index(str(bam))
    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1\n'
        + "".join(
            f"chr1\t{pos}\t.\tA\tG\t60\tPASS\t.\tGT\t" + ["0|1", "1|0"][i % 2] + "\n"
            for i, pos in enumerate(positions)
        )
    )
    barcodes, groups, features = [
        tmp_path / name for name in ["barcodes.tsv", "groups.tsv", "features.bed"]
    ]
    barcodes.write_text("".join(f"cell{i}\n" for i in range(4)))
    groups.write_text("cell0\tA\ncell1\tA\ncell2\tB\ncell3\tB\n")
    features.write_text("chr1\t90\t210\tp0\nchr1\t290\t310\tp1\nchr1\t390\t610\tp2\n")
    return bam, vcf, barcodes, groups, features, historical


@pytest.mark.rust
@pytest.mark.parametrize("command", ["find-imbalance-sc", "compare-imbalance"])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("pc", [0, 1])
def test_bam_to_h5ad_to_analysis_matches_archive(
    tmp_path, synthetic_count_bundle, monkeypatch, command, phased, pc
):
    import shutil

    if not shutil.which("bedtools"):
        pytest.skip("bedtools required for feature intersection")
    bam, vcf, barcodes, groups, features, historical = synthetic_count_bundle
    assert sc_counter.RUST_SC_AVAILABLE, "Native counting must be available for CLI parity"
    monkeypatch.setattr(
        sc_counter,
        "count_bc_snp_alleles",
        lambda *a, **k: pytest.fail("CLI silently used the Python reference counter"),
    )
    # Metadata conversion must work without the undeclared optional PyArrow package.
    monkeypatch.setattr(
        pl.DataFrame, "to_pandas", lambda *a, **k: pytest.fail("PyArrow-dependent conversion")
    )
    counts = tmp_path / "counts.h5ad"
    result = CliRunner().invoke(
        count_app,
        [
            "count-variants-sc",
            str(bam),
            str(vcf),
            str(barcodes),
            "--samples",
            "sample1",
            "--feature",
            str(features),
            "-o",
            str(counts),
        ],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    measured = ad.read_h5ad(counts)
    assert measured.shape == (4, 6)
    assert measured.obs_names.tolist() == [f"cell{i}" for i in range(4)]
    for layer in ["ref", "alt"]:
        np.testing.assert_array_equal(
            measured.layers[layer].toarray(), historical.layers[layer].toarray().T
        )
    output = tmp_path / "results.tsv"
    result = CliRunner().invoke(
        analysis_app,
        [
            command,
            str(counts),
            str(groups),
            "--sample",
            "sample1",
            "--phased" if phased else "--unphased",
            "--pseudocount",
            str(pc),
            "-o",
            str(output),
        ],
    )
    assert result.exit_code == 0, (result.output, result.exception)
    archive = load_archive()
    function = (
        archive["as_analysis_sc"].get_imbalance_sc
        if command == "find-imbalance-sc"
        else archive["compare_ai"].get_compared_imbalance
    )
    reference = measured.T.copy()
    reference.var["group"] = ["A", "A", "B", "B"]
    with contextlib.redirect_stdout(io.StringIO()):
        expected = function(
            reference,
            sample="sample1",
            groups=["A", "B"],
            phased=phased,
            pseudocount=pc,
            min_count=10,
        )
    assert expected
    for key, frame in expected.items():
        suffix = key if isinstance(key, str) else "_".join(key)
        observed = pd.read_csv(tmp_path / f"results_{suffix}.tsv", sep="\t")
        comparison = compare_frames(frame, observed)
        assert comparison["status"] == "PASS", comparison


@pytest.mark.parametrize("explicit_default", [False, True])
def test_native_counter_unavailable_fails_before_reading_input(monkeypatch, explicit_default):
    monkeypatch.setattr(sc_counter, "RUST_SC_AVAILABLE", False)
    options = {"use_rust": True} if explicit_default else {}
    with pytest.raises(ImportError, match="requires the wasp2_rust native extension"):
        sc_counter.make_count_matrix("missing.bam", pl.DataFrame(), {}, **options)


def test_python_reference_counting_is_explicitly_available(synthetic_count_bundle, monkeypatch):
    bam, _vcf, _barcodes, _groups, _features, historical = synthetic_count_bundle
    monkeypatch.setattr(sc_counter, "RUST_SC_AVAILABLE", False)
    variants = pl.DataFrame(
        {
            "chrom": ["chr1"] * 6,
            "pos": [100 + 100 * i for i in range(6)],
            "ref": ["A"] * 6,
            "alt": ["G"] * 6,
        }
    )
    observed = sc_counter.make_count_matrix(
        str(bam), variants, {f"cell{i}": i for i in range(4)}, use_rust=False
    )
    for layer in ["ref", "alt"]:
        np.testing.assert_array_equal(
            observed.layers[layer].toarray(), historical.layers[layer].toarray().T
        )


def test_counting_cli_requires_native_counter(synthetic_count_bundle, monkeypatch, tmp_path):
    bam, vcf, barcodes, _groups, _features, _historical = synthetic_count_bundle
    monkeypatch.setattr(sc_counter, "RUST_SC_AVAILABLE", False)
    output = tmp_path / "counts.h5ad"
    result = CliRunner().invoke(
        count_app,
        ["count-variants-sc", str(bam), str(vcf), str(barcodes), "-o", str(output)],
    )
    assert result.exit_code != 0
    assert isinstance(result.exception, ImportError)
    assert "requires the wasp2_rust native extension" in str(result.exception)
    assert not output.exists()


@pytest.mark.parametrize("threads", [1, 4])
def test_native_count_stats_match_python_reference(tmp_path, threads):
    wasp2_rust = pytest.importorskip("wasp2_rust")
    bam_path = tmp_path / "qc.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(bam_path, "wb", header=header) as bam:
        for name, barcode, cigar in [
            ("known", "cell", "30M"),
            ("unknown", "other", "30M"),
            ("missing", None, "30M"),
            ("gap", "cell", "10M1D20M"),
        ]:
            read = pysam.AlignedSegment(bam.header)
            read.query_name = name
            read.reference_id, read.reference_start, read.flag = 0, 90, 0
            read.cigarstring, read.query_sequence = cigar, "A" * 30
            read.query_qualities = [30] * 30
            if barcode is not None:
                read.set_tag("CB", barcode)
            bam.write(read)
    pysam.index(str(bam_path))
    variants = pl.DataFrame(
        {
            "index": [0, 1],
            "chrom": ["chr1", "chr1"],
            "pos": [101, 111],
            "ref": ["A", "A"],
            "alt": ["G", "G"],
        }
    )
    expected = CountStatsSC()
    with pysam.AlignmentFile(bam_path) as bam:
        count_bc_snp_alleles(
            bam, {"cell": 0}, "chr1", iter([(0, 101, "A", "G"), (1, 111, "A", "G")]), expected
        )
    actual = CountStatsSC()
    sc_counter.count_bc_snp_alleles_rust(str(bam_path), {"cell": 0}, variants, actual, threads)
    pd.testing.assert_frame_equal(actual.stats_to_df(), expected.stats_to_df())
    for name in ("ref_count", "alt_count", "other_count"):
        assert dict(getattr(actual, name)) == dict(getattr(expected, name))
    # The established native COO API remains available and unchanged.
    counter = wasp2_rust.BamCounterSC(str(bam_path))
    regions = list(variants.select(["index", "chrom", "pos", "ref", "alt"]).iter_rows())
    coo, _ = counter.count_bc_alleles_with_stats(regions, {"cell": 0}, 0, threads)
    assert sorted(coo) == sorted(counter.count_bc_alleles(regions, {"cell": 0}, 0, threads))


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("reverse", [False, True])
def test_reused_fragment_names_are_local_to_the_cell(tmp_path, threads, reverse):
    native = pytest.importorskip("wasp2_rust")
    path = tmp_path / "cells.bam"
    cells = {"A": 0, "B": 1}
    header = {"SQ": [{"SN": "chr1", "LN": 1000}]}
    records = [("A", "A"), ("B", "G")]
    if reverse:
        records.reverse()
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for barcode, base in records:
            for flag in (65, 129):
                read = pysam.AlignedSegment(bam.header)
                read.query_name = "shared-name"
                read.reference_id, read.reference_start, read.flag = 0, 90, flag
                read.cigarstring, read.query_sequence = "30M", base * 30
                read.query_qualities = [30] * 30
                read.set_tag("CB", barcode)
                bam.write(read)
    pysam.index(str(path))
    sites = [(0, 101, "A", "G"), (1, 111, "A", "G")]
    reference = CountStatsSC()
    with pysam.AlignmentFile(path) as bam:
        count_bc_snp_alleles(bam, cells, "chr1", iter(sites), reference)
    regions = [(idx, "chr1", pos, ref, alt) for idx, pos, ref, alt in sites]
    votes, stats = native.BamCounterSC(str(path)).count_bc_alleles_with_stats(
        regions, cells, 0, threads
    )
    assert sorted(votes) == [(0, 0, 1, 0, 0), (0, 1, 0, 1, 0)]
    assert reference.ref_count[(0, 0)] == reference.alt_count[(0, 1)] == 1
    assert reference.reads_counted["chr1"] == stats["chr1"]["reads_counted"] == 2
    assert (
        reference.reads_skipped_prev_counted["chr1"]
        == stats["chr1"]["reads_skipped_prev_counted"]
        == 6
    )
