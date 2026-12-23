"""Standalone fragment voting at the first classifiable SNV."""

import pysam
import pytest

import wasp2_rust
from counting.count_alleles_sc import CountStatsSC, count_bc_snp_alleles

SITES = [("chr1", 101, "A", "G"), ("chr1", 111, "A", "G")]
CELL_SITES = [(i, *site) for i, site in enumerate(SITES)]
CELLS = {"A": 0, "B": 1}


def _write_bam(tmp_path, rows):
    path = tmp_path / "mates.bam"
    with pysam.AlignmentFile(path, "wb", header={"SQ": [{"SN": "chr1", "LN": 1000}]}) as bam:
        for name, barcode, flag, base, qual in rows:
            read = pysam.AlignedSegment(bam.header)
            read.query_name = name
            read.reference_id, read.reference_start, read.flag = 0, 100, flag
            read.cigarstring, read.query_sequence = "20M", base + "A" * 19
            read.query_qualities = [qual] + [35] * 19
            if barcode is not None:
                read.set_tag("CB", barcode)
            bam.write(read)
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("threads", [1, 4])
@pytest.mark.parametrize("reverse", [False, True])
def test_conflicting_mates_consume_first_site_without_voting(tmp_path, reverse, threads):
    rows = [("pair", "A", 65, "A", 35), ("pair", "A", 129, "G", 35)]
    path = _write_bam(tmp_path, rows[::-1] if reverse else rows)
    bulk = wasp2_rust.BamCounter(path)
    cell = wasp2_rust.BamCounterSC(path)
    assert bulk.count_alleles(SITES, 0, threads) == [(0, 0, 0), (0, 0, 0)]
    counts, stats = cell.count_bc_alleles_with_stats(CELL_SITES, CELLS, 0, threads)
    assert counts == []
    assert stats["chr1"].get("reads_counted", 0) == stats["chr1"]["num_barcodes"] == 0

    # If the agreed site is encountered first it gets one vote, even though
    # these same two alignments contradict each other at the next SNV.
    assert bulk.count_alleles(SITES[::-1], 0, threads) == [(1, 0, 0), (0, 0, 0)]
    assert cell.count_bc_alleles(CELL_SITES[::-1], CELLS, 0, threads) == [(1, 0, 1, 0, 0)]


@pytest.mark.parametrize("reverse", [False, True])
def test_conflict_is_local_to_one_cell_and_name(tmp_path, reverse):
    rows = [
        ("shared", "A", 65, "A", 35),
        ("shared", "B", 65, "G", 35),
        ("shared", "A", 129, "G", 35),
        ("shared", "B", 129, "G", 35),
        ("other", "A", 65, "A", 35),
        ("other", None, 129, "G", 35),
        ("other", "unknown", 129, "G", 35),
    ]
    path = _write_bam(tmp_path, rows[::-1] if reverse else rows)
    counts, stats = wasp2_rust.BamCounterSC(path).count_bc_alleles_with_stats(CELL_SITES, CELLS)
    assert sorted(counts) == [(0, 0, 1, 0, 0), (0, 1, 0, 1, 0)]
    assert stats["chr1"]["reads_counted"] == stats["chr1"]["num_barcodes"] == 2
    assert stats["chr1"]["reads_skipped_no_barcode"] == 2
    assert stats["chr1"]["reads_skipped_barcode_no_index"] == 2


def test_all_eligible_primary_calls_participate_in_conflicts(tmp_path):
    rows = [
        ("low", "A", 65, "G", 2),
        ("low", "A", 129, "A", 35),
        ("same_end", "A", 65, "A", 35),
        ("same_end", "A", 65, "G", 35),
        ("unpaired", "A", 0, "A", 35),
        ("unpaired", "A", 0, "G", 35),
    ]
    for extra in (256, 1024, 2048):
        rows.extend(
            [
                (str(extra), "A", 65, "A", 35),
                (str(extra), "A", 129 | extra, "G", 35),
                (str(extra), "A", 129, "A", 35),
            ]
        )
    path = _write_bam(tmp_path, rows)
    # Only the low-quality pair and the two nonprimary controls agree in bulk.
    # Single-cell counting also excludes the discordant duplicate-marked record.
    assert wasp2_rust.BamCounter(path).count_alleles(SITES, 10) == [(3, 0, 0), (0, 0, 0)]
    assert wasp2_rust.BamCounterSC(path).count_bc_alleles(CELL_SITES, CELLS, 10) == [
        (0, 0, 4, 0, 0)
    ]


@pytest.mark.parametrize("extra", [256, 1024, 2048])
def test_nonprimary_or_duplicate_cannot_mask_primary_conflict(tmp_path, extra):
    path = _write_bam(
        tmp_path,
        [
            ("pair", "A", 129 | extra, "A", 35),
            ("pair", "A", 65, "A", 35),
            ("pair", "A", 129, "G", 35),
        ],
    )
    assert wasp2_rust.BamCounter(path).count_alleles(SITES) == [(0, 0, 0), (0, 0, 0)]
    assert wasp2_rust.BamCounterSC(path).count_bc_alleles(CELL_SITES, CELLS) == []


@pytest.mark.parametrize("reverse", [False, True])
def test_missing_quality_cannot_cancel_qualified_mate(tmp_path, reverse):
    rows = [("pair", "A", 65, "A", 35), ("pair", "A", 129, "G", 255)]
    path = _write_bam(tmp_path, rows[::-1] if reverse else rows)
    assert wasp2_rust.BamCounter(path).count_alleles(SITES, 10) == [(1, 0, 0), (0, 0, 0)]
    assert wasp2_rust.BamCounterSC(path).count_bc_alleles(CELL_SITES, CELLS, 10) == [
        (0, 0, 1, 0, 0)
    ]


@pytest.mark.parametrize("reverse", [False, True])
def test_python_cell_votes_and_diagnostics_match_native(tmp_path, reverse):
    rows = [
        ("shared", "A", 65, "A", 35),
        ("shared", "B", 65, "G", 35),
        ("shared", "A", 129, "G", 35),
        ("shared", "B", 129, "G", 35),
    ]
    if reverse:
        rows.reverse()
    rows.extend(
        [
            ("same_end", "B", 65, "A", 35),
            ("same_end", "B", 65, "G", 35),
            ("same_end", "B", 129 | 1024, "G", 35),
            ("other", "B", 65, "C", 35),
            ("other", "B", 129, "G", 35),
        ]
    )
    path = _write_bam(tmp_path, rows)
    reference = CountStatsSC()
    with pysam.AlignmentFile(path) as bam:
        sites = ((idx, pos, ref, alt) for idx, _, pos, ref, alt in CELL_SITES)
        count_bc_snp_alleles(bam, CELLS, "chr1", sites, reference)

    counts, stats = wasp2_rust.BamCounterSC(path).count_bc_alleles_with_stats(CELL_SITES, CELLS)
    assert counts == [(0, 1, 0, 2, 0)]
    assert reference.ref_count == reference.other_count == {}
    assert reference.alt_count == {(0, 1): 2}
    assert reference.reads_counted["chr1"] == stats["chr1"]["reads_counted"] == 2
    assert reference.num_barcodes["chr1"] == stats["chr1"]["num_barcodes"] == 1
    assert (
        reference.reads_skipped_prev_counted["chr1"]
        == stats["chr1"]["reads_skipped_prev_counted"]
        == 12
    )


@pytest.mark.parametrize("bases, expected", [("AGG", None), ("CGG", (0, 1, 0)), ("CAA", (1, 0, 0))])
@pytest.mark.parametrize("reverse", [False, True])
def test_fragment_reduction_is_order_independent(tmp_path, bases, expected, reverse):
    rows = [("same", "A", 65, base, 35) for base in bases]
    path = _write_bam(tmp_path, rows[::-1] if reverse else rows)
    assert wasp2_rust.BamCounter(path).count_alleles(SITES) == [
        expected or (0, 0, 0),
        (0, 0, 0),
    ]
    assert wasp2_rust.BamCounterSC(path).count_bc_alleles(CELL_SITES, CELLS) == (
        [(0, 0, *expected)] if expected else []
    )
