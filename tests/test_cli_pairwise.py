"""Bounded public CLI interactions. Check the covering arrays independently of selection."""

import json
import re
from itertools import combinations, product

import anndata as ad
import pysam
import pytest
from typer.testing import CliRunner

from analysis.__main__ import app as analyze
from analysis.run_analysis import run_ai_analysis
from counting.__main__ import app as count
from mapping.__main__ import app as mapping
from tests.counting.test_context_cli import ALT, FOCAL, REF, SEQ, SNV, table, vcf, write_bam
from tests.mapping.test_mapping_phase_cli import inputs as mapping_inputs

# Explicit rows keep the same regression inputs and pytest IDs across releases.
MAPPING = [
    ("A", "auto", 1, "vcf", "long"),
    ("A", "phased", 4, "vcf.gz", "alias"),
    ("A,B", "auto", 1, "vcf.gz", "alias"),
    ("A,B", "phased", 4, "vcf", "long"),
    ("B,A", "auto", 4, "vcf", "alias"),
    ("B,A", "phased", 1, "vcf.gz", "long"),
    ("A", "unphased", 1, "vcf", "long"),
    ("A", "unphased", 4, "vcf.gz", "alias"),
]
COUNTING = [
    ("bulk", "snv", "auto", "long", "literal"),
    ("bulk", "joint", "explicit", "alias", "file"),
    ("cell", "indel", "auto", "long", "file"),
    ("cell", "indel", "explicit", "alias", "literal"),
    ("cell", "snv", "auto", "alias", "file"),
    ("cell", "joint", "auto", "long", "literal"),
    ("bulk", "indel", "explicit", "long", "literal"),
    # Single-cell and bulk use different compatibility flags for joint mode.
    ("cell", "joint", "explicit", "alias", "file"),
]
ANALYSIS = [
    ("snv", False, "original-csv", 0, 10, "long"),
    ("snv", True, "centered", 1, 14, "alias"),
    ("feature", False, "original-csv", 0, 14, "alias"),
    ("feature", True, "centered", 1, 10, "long"),
    ("snv", False, "original-csv", 1, 10, "alias"),
    ("snv", False, "centered", 0, 14, "long"),
    ("snv", True, "original-csv", 0, 10, "long"),
]


def test_all_feasible_pairs():
    def check(rows, universe):
        valid = set(universe)
        assert len(rows) == len(set(rows))
        assert set(rows) <= valid
        for i, j in combinations(range(len(rows[0])), 2):
            expected = {(row[i], row[j]) for row in valid}
            assert {(row[i], row[j]) for row in rows} == expected, (i, j)

    spelling = ("long", "alias")
    donors = ("A", "A,B", "B,A")
    phases = ("auto", "phased", "unphased")
    reads = product(donors, phases, (1, 4), ("vcf", "vcf.gz"), spelling)
    check(MAPPING, (r for r in reads if not ("," in r[0] and r[1] == "unphased")))
    counts = product(
        ("bulk", "cell"),
        ("snv", "indel", "joint"),
        ("auto", "explicit"),
        spelling,
        ("literal", "file"),
    )
    check(COUNTING, (r for r in counts if not (r[1] == "snv" and r[2] == "explicit")))
    check(
        ANALYSIS,
        product(
            ("snv", "feature"),
            (True, False),
            ("original-csv", "centered"),
            (0, 1),
            (10, 14),
            spelling,
        ),
    )


@pytest.mark.parametrize("samples,phase,threads,encoding,spelling", MAPPING)
def test_snv_swaps(tmp_path, samples, phase, threads, encoding, spelling):
    mapping_inputs(tmp_path, second_gt="0|1")
    path = tmp_path / "donor.vcf"
    alt = path.read_text().splitlines()[-1].split("\t")[4]
    if encoding == "vcf.gz":
        path = pysam.tabix_index(str(path), preset="vcf")
    bam, out = tmp_path / "reads.bam", tmp_path / "out"
    with pysam.AlignmentFile(bam) as source:
        read = next(source)
    expected = read.query_sequence[:59] + alt + read.query_sequence[60:]
    args = ["make-reads", str(bam), str(path), "--single", "--threads", str(threads)]
    if spelling == "alias":
        args += ["-s", samples, "-o", str(out), "--snps-only"]
    else:
        args += ["--samples", samples, "--outdir", str(out), "--variants", "snv"]
    if phase != "auto":
        args.append(f"--{phase}")
    result = CliRunner().invoke(mapping, args)
    assert result.exit_code == 0, (result.output, result.exception)
    receipt = json.loads((out / "reads_wasp_data_files.json").read_text())
    assert receipt["phase_policy"] == phase
    with pysam.FastxFile(str(out / "reads_swapped_alleles.fq")) as records:
        assert [(r.sequence, r.quality) for r in records] == [(expected, read.qual)]


@pytest.mark.parametrize("scope,mode,background,spelling,selection", COUNTING)
def test_site_votes(tmp_path, scope, mode, background, spelling, selection):
    ref = tmp_path / "ref.fa"
    ref.write_text(">chrT\n" + SEQ.ljust(250, "A") + "\n")
    pysam.faidx(str(ref))
    variants = vcf(tmp_path / "donor.vcf", [SNV, FOCAL])
    bam = tmp_path / "reads.bam"
    write_bam(bam, [("a", "A", REF, "49M", 0), ("b", "B", ALT, "19M2I30M", 0)])
    cell = scope == "cell"
    out = tmp_path / ("counts.h5ad" if cell else "counts.tsv")
    args = ["count-variants-sc" if cell else "count-variants", str(bam), str(variants)]
    if cell:
        cells = tmp_path / "cells"
        cells.write_text("A\nB\n")
        args.append(str(cells))
    sample = "D"
    if selection == "file":
        names = tmp_path / "names"
        names.write_text("D\n")
        sample = str(names)
    if spelling == "alias":
        args += ["-s", sample, "-o", str(out)]
    else:
        args += ["--samples", sample, "--out_file", str(out)]
    if spelling == "alias" and mode == "joint":
        args.append("--indels" if cell else "--include-indels")
    else:
        args += ["--variants", mode]
    if mode != "snv":
        args += ["--reference", str(ref)]
    if background == "explicit":
        args += ["--background-vcf", str(variants)]
    result = CliRunner().invoke(count, args)
    assert result.exit_code == 0, (result.output, result.exception)

    # Both reads match the SNV reference. Only B carries the insertion.
    expected = {}
    if mode != "indel":
        expected[SNV[0]] = ((1, 0), (1, 0))
    if mode != "snv":
        expected[FOCAL[0]] = ((1, 0), (0, 1))
    if cell:
        matrix = ad.read_h5ad(out)
        assert list(matrix.obs_names) == ["A", "B"]
        assert sorted(map(int, matrix.var["pos"])) == sorted(expected)
        for i, pos in enumerate(matrix.var["pos"]):
            votes = tuple(tuple(matrix.layers[k][j, i] for k in ("ref", "alt")) for j in (0, 1))
            assert votes == expected[int(pos)]
    else:
        rows = table(out)
        assert sorted(int(r["pos"]) for r in rows) == sorted(expected)
        for r in rows:
            totals = tuple(map(sum, zip(*expected[int(r["pos"])])))
            assert (int(r["ref_count"]), int(r["alt_count"])) == totals


@pytest.mark.parametrize("unit,phased,policy,pc,minimum,spelling", ANALYSIS)
def test_analysis_matches_api(tmp_path, unit, phased, policy, pc, minimum, spelling):
    data = tmp_path / "counts.tsv"
    data.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        "chr1\t1\tA\tG\t0|1\tr0\t7\t3\t0\n"
        "chr1\t2\tA\tG\t1|0\tr0\t12\t3\t0\n"
        "chr1\t3\tA\tG\t0|1\tr1\t20\t10\t0\n"
        "chr1\t4\tA\tG\t1|0\tr1\t3\t21\t0\n"
    )
    api, out = tmp_path / "api.tsv", tmp_path / "cli.tsv"
    snv = unit == "snv"
    run_ai_analysis(
        str(data),
        out_file=str(api),
        per_variant=snv,
        region_col=None if snv else "region",
        numeric_policy=policy,
        phased=phased,
        min_count=minimum,
        pseudocount=pc,
    )
    args = ["find-imbalance", str(data), "--numeric-policy", policy]
    if phased:
        args.append("--phased")
    if spelling == "alias":
        args += ["-p", str(pc), "--min_count", str(minimum), "-o", str(out)]
        args += ["--snv-solo"] if snv else ["--region_col", "region"]
    else:
        args += ["--pseudocount", str(pc), "--min", str(minimum), "--output", str(out)]
        args += ["--per-variant"] if snv else ["--region-col", "region"]
    result = CliRunner().invoke(analyze, args)
    assert result.exit_code == 0, (result.output, result.exception)
    rows = table(out)
    expected = ["r0", "r1"]
    if snv:
        expected = [f"chr1_{i}" for i, n in enumerate((10, 15, 30, 24), 1) if n >= minimum]
    assert sorted(r["region"] for r in rows) == expected
    assert sorted(rows, key=lambda r: r["region"]) == sorted(table(api), key=lambda r: r["region"])


@pytest.mark.parametrize(
    "app,command,options,diagnostic",
    [
        (mapping, "make-reads", ["--samples", "A,B", "--unphased"], "Unphased multi-sample"),
        (
            count,
            "count-variants",
            ["--variants", "snv", "--background-vcf", "donor.vcf"],
            "--background-vcf",
        ),
        (
            count,
            "count-variants-sc",
            ["--variants", "snv", "--background-vcf", "donor.vcf"],
            "--background-vcf",
        ),
        (analyze, "find-imbalance", ["--min-donor-observations", "50"], "--scope"),
        (
            analyze,
            "find-imbalance",
            ["--numeric-policy", "centered", "--model", "linear"],
            "Centered arithmetic",
        ),
    ],
    ids=[
        "multi-unphased",
        "bulk-background",
        "cell-background",
        "donor-default",
        "centered-linear",
    ],
)
def test_invalid_requests(tmp_path, app, command, options, diagnostic):
    output = tmp_path / "result"
    if app is mapping:
        args = mapping_inputs(tmp_path, second_gt="0|1")[:4]
    elif app is count:
        args = [command, "reads.bam", "donor.vcf"]
        if command.endswith("-sc"):
            args.append("cells")
    else:
        args = [command, "counts.tsv"]
    runner = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})
    result = runner.invoke(app, [*args, *options, "-o", str(output)])
    text = re.sub(r"\x1b\[[0-9;]*m", "", result.output)
    assert result.exit_code == 2, (text, result.exception)
    assert diagnostic in text
    assert not output.exists() or not list(output.iterdir())
