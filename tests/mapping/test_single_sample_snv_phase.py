"""Independent fragment-level expectations for the single-sample SNV workflow."""

import itertools
import json
from pathlib import Path

import pysam
import pytest

from mapping.run_mapping import run_make_remap_reads, run_make_remap_reads_unified


def inputs(root, sites, *, paired=False, bcf=False):
    root.mkdir(parents=True, exist_ok=True)
    header = pysam.VariantHeader()
    header.contigs.add("chr1", length=1000)
    header.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    header.add_line('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">')
    header.add_sample("donor")
    vcf = root / ("sites.bcf" if bcf else "sites.vcf")
    with pysam.VariantFile(vcf, "wb" if bcf else "w", header=header) as out:
        for pos, phased, block in sites:
            record = out.new_record(contig="chr1", start=pos, alleles=("A", "C"))
            sample = record.samples["donor"]
            sample["GT"] = (0, 1)
            sample.phased = phased
            if block is not None:
                sample["PS"] = block
            out.write(record)
    bam = root / "input.bam"
    with pysam.AlignmentFile(
        bam, "wb", header={"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    ) as out:
        for mate, start in enumerate([100, 110] if paired else [100]):
            read = pysam.AlignedSegment(out.header)
            read.query_name = "fragment"
            read.flag = [99, 147][mate] if paired else 0
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigarstring = "24M"
            read.query_sequence = "A" * 24
            read.query_qualities = list(range(10, 34))
            if paired:
                read.next_reference_id = 0
                read.next_reference_start = [110, 100][mate]
                read.template_length = [34, -34][mate]
            read.set_tag("CB", "cell-1")
            out.write(read)
    pysam.index(str(bam))
    return str(bam), str(vcf)


def run(root, sites, *, paired=False, bcf=False, **options):
    bam, vcf = inputs(root, sites, paired=paired, bcf=bcf)
    receipt = root / "out.json"
    run_make_remap_reads(
        bam,
        vcf,
        samples=["donor"],
        is_paired=paired,
        out_dir=str(root),
        temp_loc=str(root),
        out_json=str(receipt),
        **options,
    )
    return json.loads(receipt.read_text())


def records(path):
    with pysam.FastxFile(str(path)) as reader:
        return [(r.name, r.sequence, r.quality) for r in reader]


@pytest.mark.parametrize("bcf", [False, True])
def test_mixed_and_phase_sets_across_overlapping_mates(tmp_path, bcf):
    # 105 and 112 share a block, 116 is unphased on both mates, 130 belongs to a second block.
    sites = [(105, True, 17), (112, True, 17), (116, False, None), (130, True, 23)]
    meta = run(tmp_path, sites, paired=True, bcf=bcf)
    first, second = records(meta["remap_fq1"]), records(meta["remap_fq2"])
    assert len(first) == len(second) == 7
    observed = set()
    for i, ((n1, s1, q1), (n2, s2, q2)) in enumerate(zip(first, second), 1):
        assert n1.endswith(f"_{i}_7/1") and n2[:-2] == n1[:-2]
        assert q1 == q2[::-1]
        s2 = s2.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        assert s1[5] == s1[12] == s2[2]
        assert s1[16] == s2[6]
        observed.add((s1[5], s1[16], s2[20]))
    assert observed == set(itertools.product("AC", repeat=3)) - {("A",) * 3}
    assert meta["phase_telemetry"] == {
        "phased_hets": 3,
        "unphased_hets": 1,
        "dropped_exceeded_max_seqs": 0,
    }
    for parallel in (True, False):
        result = run_make_remap_reads_unified(
            str(tmp_path / "input.bam"),
            bed_file=meta["vcf_bed"],
            out_dir=str(tmp_path / f"unified-{parallel}"),
            compress_output=False,
            use_parallel=parallel,
        )
        assert records(result["remap_fq1"]) == first
        assert records(result["remap_fq2"]) == second


@pytest.mark.parametrize(
    ("n", "limit", "expected"), [(1, 1, 1), (2, 3, 3), (6, 64, 63), (7, 64, 0)]
)
def test_fully_unphased_and_cap(tmp_path, n, limit, expected):
    sites = [(101 + i, False, None) for i in range(n)]
    meta = run(tmp_path, sites, max_seqs=limit)
    output = records(meta["remap_fq1"])
    assert len(output) == expected
    assert meta["phase_telemetry"]["dropped_exceeded_max_seqs"] == int(not expected)
    if expected:
        assert {s[1 : n + 1] for _, s, _ in output} == {
            "".join(p) for p in itertools.product("AC", repeat=n)
        } - {"A" * n}


def test_explicit_phase_policies(tmp_path):
    sites = [(105, True, 8), (111, True, 8)]
    auto = run(tmp_path / "auto", sites)
    forced = run(tmp_path / "force", sites, is_phased=False)
    assert len(records(auto["remap_fq1"])) == 1
    assert len(records(forced["remap_fq1"])) == 3
    with pytest.raises(ValueError, match="chr1:112"):
        run(tmp_path / "strict", [(105, True, 8), (111, False, None)], is_phased=True)


def test_pgen_mixed_selected_sample(tmp_path):
    import numpy as np

    pgenlib = pytest.importorskip("pgenlib")
    bam, _ = inputs(tmp_path, [])
    path = tmp_path / "mixed.pgen"
    path.with_suffix(".psam").write_text("#IID\ndonor\n")
    path.with_suffix(".pvar").write_text(
        "#CHROM\tPOS\tID\tREF\tALT\n1\t106\ta\tA\tC\n1\t112\tb\tA\tC\n"
    )
    with pgenlib.PgenWriter(bytes(path), 1, variant_ct=2, hardcall_phase_present=True) as writer:
        for phased in (True, False):
            writer.append_alleles(np.array([0, 1], dtype=np.int32), all_phased=phased)
    receipt = tmp_path / "out.json"
    run_make_remap_reads(
        bam,
        str(path),
        samples=["donor"],
        is_paired=False,
        out_dir=str(tmp_path),
        out_json=str(receipt),
    )
    meta = json.loads(receipt.read_text())
    assert len(records(meta["remap_fq1"])) == 3
    assert meta["phase_telemetry"]["unphased_hets"] == 1


def test_unphased_only_fragment_in_majority_phased_file(tmp_path):
    sites = [(i, True, None) for i in range(100)] + [(110, False, None)]
    meta = run(tmp_path, sites)
    assert meta["phase_telemetry"]["phased_hets"] == 100
    assert meta["phase_telemetry"]["unphased_hets"] == 1
    assert [r[1][10] for r in records(meta["remap_fq1"])] == ["C"]


def test_reversed_haplotype_orientation_and_incompatible_observation_limit(tmp_path):
    sites = [(105, True, 9), (110, True, 9), (114, False, None)]
    bam, vcf = inputs(tmp_path, sites)
    source = Path(vcf)
    lines = source.read_text().splitlines()
    lines[-2] = lines[-2].replace("0|1:9", "1|0:9")
    assert "1|0" in lines[-2]
    source.write_text("\n".join(lines) + "\n")
    # Original AAA cannot occur on this phased block, so all four children
    # differ from the original despite there being just two independent axes.
    for cap in (4, 3):
        out = tmp_path / f"limit_{cap}"
        j = out / "out.json"
        run_make_remap_reads(
            bam,
            vcf,
            samples=["donor"],
            is_paired=False,
            out_dir=str(out),
            out_json=str(j),
            max_seqs=cap,
        )
        meta = json.loads(j.read_text())
        children = records(meta["remap_fq1"])
        got = {tuple(seq[i] for i in (5, 10, 14)) for _, seq, _ in children}
        expected = set(itertools.product(("A", "C"), repeat=3))
        expected = {p for p in expected if p[0] != p[1]} if cap == 4 else set()
        assert got == expected
        assert meta["phase_telemetry"]["dropped_exceeded_max_seqs"] == int(cap == 3)


@pytest.mark.parametrize("paired", [False, True])
def test_phased_block_inside_mixed_file_has_genomically_ordered_edits(tmp_path, paired):
    # With this dense set the interval tree visits overlapping sites out of order.
    # Every site on the fragment shares a block. A distant site has unknown phase.
    sites = [(i, True, 12) for i in range(60, 170)] + [(200, False, None)]
    meta = run(tmp_path, sites, paired=paired)
    assert [seq for _, seq, _ in records(meta["remap_fq1"])] == ["C" * 24]
    if paired:
        assert [seq for _, seq, _ in records(meta["remap_fq2"])] == ["G" * 24]


@pytest.mark.parametrize("paired", [False, True])
def test_phased_without_ps_orders_snvs(tmp_path, paired):
    bam, vcf = inputs(tmp_path, [], paired=paired)
    # Dense sites trigger non-genomic interval-tree visitation. Encode an
    # observable pattern in haplotype 2 and keep haplotype 1 all reference.
    positions = range(60, 170)
    alleles = {pos: "CGT"[pos % 3] for pos in positions}
    with Path(vcf).open("w") as out:
        out.write(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tdonor\n"
        )
        for pos, alt in alleles.items():
            out.write(f"chr1\t{pos + 1}\t.\tA\t{alt}\t.\tPASS\t.\tGT\t0|1\n")
    receipt = tmp_path / "out.json"
    run_make_remap_reads(
        bam,
        vcf,
        samples=["donor"],
        is_paired=paired,
        out_dir=str(tmp_path),
        out_json=str(receipt),
    )
    meta = json.loads(receipt.read_text())
    qualities = "".join(chr(33 + q) for q in range(10, 34))
    for mate, start in enumerate([100, 110] if paired else [100], 1):
        expected = "".join(alleles[pos] for pos in range(start, start + 24))
        expected_qual = qualities
        if mate == 2:
            expected = expected.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            expected_qual = qualities[::-1]
        assert [(s, q) for _, s, q in records(meta[f"remap_fq{mate}"])] == [
            (expected, expected_qual)
        ]
