"""Public-API regressions for reference identity in WASP remapping filters."""

import subprocess
import sys

import pysam
import pytest

wasp2_rust = pytest.importorskip("wasp2_rust")

ORIGINAL_NAME = "fragment"
CANDIDATE_NAME = "fragment_WASP_100_200_1_1"


def header(names=("chr1", "chr2"), lengths=None):
    lengths = lengths or [1000] * len(names)
    return pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6"},
            "SQ": [{"SN": name, "LN": length} for name, length in zip(names, lengths)],
            "RG": [{"ID": "a"}, {"ID": "b"}],
        }
    )


def read(
    hdr, name, first, contig="chr1", position=None, mate_contig=None, mate_position=None, rg="a"
):
    record = pysam.AlignedSegment(hdr)
    record.query_name = name
    record.query_sequence = "ACGT" * 5
    record.query_qualities = [30] * 20
    record.flag = 99 if first else 147
    record.reference_id = hdr.get_tid(contig)
    record.reference_start = (100 if first else 200) if position is None else position
    record.next_reference_id = hdr.get_tid(mate_contig or contig)
    record.next_reference_start = (
        (200 if first else 100) if mate_position is None else mate_position
    )
    record.mapping_quality = 60
    record.cigarstring = "20M"
    record.template_length = 120 if first else -120
    record.set_tag("RG", rg)
    return record


def pair(hdr, name, **kwargs):
    return [read(hdr, name, first, **kwargs) for first in (True, False)]


def run_filter(
    tmp_path,
    original_header,
    remapped_header,
    originals,
    remapped,
    slop=0,
    sidecar=False,
    sidecar_positions=(100, 200),
):
    source = tmp_path / "original.bam"
    alternative = tmp_path / "remapped.bam"
    output = tmp_path / "kept.bam"
    keep_file = tmp_path / "kept.txt"
    for path, hdr, records in (
        (source, original_header, originals),
        (alternative, remapped_header, remapped),
    ):
        with pysam.AlignmentFile(path, "wb", header=hdr) as handle:
            for record in records:
                handle.write(record)
    kwargs = {"same_locus_slop": slop, "keep_read_file": str(keep_file)}
    if sidecar:
        expected = tmp_path / "expected.tsv"
        expected.write_text(
            f"{CANDIDATE_NAME}\t{sidecar_positions[0]}\t{sidecar_positions[1]}\t0\t0\n"
        )
        kwargs["expected_sidecar"] = str(expected)
    result = wasp2_rust.filter_bam_wasp(str(source), str(alternative), str(output), **kwargs)
    with pysam.AlignmentFile(output, "rb") as handle:
        retained = [record.to_string() for record in handle]
    return result, retained, keep_file.read_text().splitlines()


@pytest.mark.parametrize("reordered", [False, True])
@pytest.mark.parametrize("reverse_arrival", [False, True])
def test_same_reference_preserves_original_records(tmp_path, reordered, reverse_arrival):
    original_header = header()
    remapped_header = header(("chr2", "chr1") if reordered else ("chr1", "chr2"))
    originals = pair(original_header, ORIGINAL_NAME)
    remapped = pair(remapped_header, CANDIDATE_NAME)
    if reverse_arrival:
        remapped.reverse()
    result, retained, names = run_filter(
        tmp_path, original_header, remapped_header, originals, remapped
    )
    assert result[0] == 2
    assert retained == [record.to_string() for record in originals]
    assert names == [ORIGINAL_NAME]


@pytest.mark.parametrize("reordered", [False, True])
@pytest.mark.parametrize("slop,sidecar", [(0, False), (25, False), (25, True)])
def test_matching_positions_on_wrong_reference_are_rejected(tmp_path, reordered, slop, sidecar):
    original_header = header()
    remapped_header = header(("chr2", "chr1") if reordered else ("chr1", "chr2"))
    result, retained, names = run_filter(
        tmp_path,
        original_header,
        remapped_header,
        pair(original_header, ORIGINAL_NAME),
        pair(remapped_header, CANDIDATE_NAME, contig="chr2"),
        slop,
        sidecar,
    )
    assert result[0] == 0
    assert retained == []
    assert names == []


@pytest.mark.parametrize("wrong_first", [False, True])
@pytest.mark.parametrize("reverse_arrival", [False, True])
def test_either_mate_on_wrong_reference_is_rejected(tmp_path, wrong_first, reverse_arrival):
    hdr = header()
    remapped = [
        read(
            hdr,
            CANDIDATE_NAME,
            first,
            contig="chr2" if first == wrong_first else "chr1",
            mate_contig="chr1" if first == wrong_first else "chr2",
        )
        for first in (True, False)
    ]
    if reverse_arrival:
        remapped.reverse()
    result, retained, _ = run_filter(tmp_path, hdr, hdr, pair(hdr, ORIGINAL_NAME), remapped)
    assert result[0] == 0
    assert retained == []


@pytest.mark.parametrize("reverse_arrival", [False, True])
def test_actual_alignment_positions_cannot_be_hidden_by_pnext(tmp_path, reverse_arrival):
    hdr = header()
    remapped = [
        read(hdr, CANDIDATE_NAME, True, position=300),
        read(hdr, CANDIDATE_NAME, False, mate_position=100),
    ]
    if reverse_arrival:
        remapped.reverse()
    result, retained, _ = run_filter(tmp_path, hdr, hdr, pair(hdr, ORIGINAL_NAME), remapped)
    assert result[0] == 0
    assert retained == []


@pytest.mark.parametrize(
    "case",
    [
        "missing_first",
        "missing_last",
        "duplicate_first",
        "duplicate_pair",
        "qname_rg_collision",
        "mixed_rg",
        "missing_rg",
    ],
)
def test_ambiguous_original_fragment_cannot_pass(tmp_path, case):
    hdr = header()
    originals = pair(hdr, ORIGINAL_NAME)
    if case == "missing_first":
        originals = originals[1:]
    elif case == "missing_last":
        originals = originals[:1]
    elif case == "duplicate_first":
        originals.append(read(hdr, ORIGINAL_NAME, True))
    elif case == "duplicate_pair":
        originals += pair(hdr, ORIGINAL_NAME)
    elif case == "qname_rg_collision":
        originals += pair(hdr, ORIGINAL_NAME, rg="b")
    elif case == "mixed_rg":
        originals[1].set_tag("RG", "b")
    elif case == "missing_rg":
        originals[1].set_tag("RG", None)
    result, retained, _ = run_filter(tmp_path, hdr, hdr, originals, pair(hdr, CANDIDATE_NAME))
    assert result[0] == 0
    assert retained == []


@pytest.mark.parametrize("kind", ["length_mismatch", "unknown_reference"])
def test_incompatible_reference_dictionary_cannot_pass(tmp_path, kind):
    original_header = header()
    remapped_header = (
        header(lengths=[2000, 1000]) if kind == "length_mismatch" else header(("unknown", "chr2"))
    )
    target = "chr1" if kind == "length_mismatch" else "unknown"
    result, retained, _ = run_filter(
        tmp_path,
        original_header,
        remapped_header,
        pair(original_header, ORIGINAL_NAME),
        pair(remapped_header, CANDIDATE_NAME, contig=target),
    )
    assert result[0] == 0
    assert retained == []


@pytest.mark.parametrize("sidecar", [False, True])
def test_existing_expected_coordinate_policy_is_preserved(tmp_path, sidecar):
    hdr = header()
    remapped = [
        read(hdr, CANDIDATE_NAME, True, position=102, mate_position=198),
        read(hdr, CANDIDATE_NAME, False, position=198, mate_position=102),
    ]
    if sidecar:
        # Exact sidecar coordinates take precedence over slop as before.
        expected = 0
    else:
        expected = 2
    result, retained, _ = run_filter(
        tmp_path, hdr, hdr, pair(hdr, ORIGINAL_NAME), remapped, slop=2, sidecar=sidecar
    )
    assert result[0] == expected
    assert len(retained) == expected


@pytest.mark.parametrize("duplicate_original", [False, True])
def test_duplicate_reference_names_cannot_pass(tmp_path, duplicate_original):
    # Isolate malformed BAM headers: the historical native implementation can
    # crash while writing an output header containing duplicate sequence names.
    script = """
import importlib.util
import pathlib
import sys
spec = importlib.util.spec_from_file_location("reference_tests", sys.argv[1])
tests = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tests)
ordinary = tests.header()
duplicate = tests.header(("chr1", "chr1"))
original_header = duplicate if sys.argv[3] == "True" else ordinary
remapped_header = ordinary if sys.argv[3] == "True" else duplicate
try:
    result, retained, _ = tests.run_filter(
        pathlib.Path(sys.argv[2]), original_header, remapped_header,
        tests.pair(ordinary, tests.ORIGINAL_NAME),
        tests.pair(ordinary, tests.CANDIDATE_NAME))
except ValueError as error:
    assert "reference" in str(error).lower() or "duplicate" in str(error).lower()
else:
    assert result[0] == 0
    assert retained == []
"""
    result = subprocess.run(
        [sys.executable, "-c", script, __file__, str(tmp_path), str(duplicate_original)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout + result.stderr


@pytest.mark.parametrize(
    "kind", ["both_mate_bits", "neither_mate_bit", "unpaired", "absent_original"]
)
def test_invalid_original_identity_cannot_pass(tmp_path, kind):
    hdr = header()
    originals = pair(hdr, ORIGINAL_NAME)
    if kind == "both_mate_bits":
        originals[0].flag |= 128
    elif kind == "neither_mate_bit":
        originals[0].flag &= ~(64 | 128)
    elif kind == "unpaired":
        originals[0].flag &= ~1
    else:
        originals = pair(hdr, "different_fragment")
    result, retained, _ = run_filter(tmp_path, hdr, hdr, originals, pair(hdr, CANDIDATE_NAME))
    assert result[0] == 0
    assert retained == []


def test_valid_projected_sidecar_coordinates_pass(tmp_path):
    hdr = header()
    remapped = [
        read(hdr, CANDIDATE_NAME, True, position=102, mate_position=198),
        read(hdr, CANDIDATE_NAME, False, position=198, mate_position=102),
    ]
    result, retained, _ = run_filter(
        tmp_path,
        hdr,
        hdr,
        pair(hdr, ORIGINAL_NAME),
        remapped,
        sidecar=True,
        sidecar_positions=(102, 198),
    )
    assert result[0] == 2
    assert len(retained) == 2


@pytest.mark.parametrize("wrong_copy_first", [False, True])
def test_every_required_candidate_must_match_reference(tmp_path, wrong_copy_first):
    hdr = header()
    right = pair(hdr, "fragment_WASP_100_200_1_2")
    wrong = pair(hdr, "fragment_WASP_100_200_2_2", contig="chr2")
    remapped = wrong + right if wrong_copy_first else right + wrong
    result, retained, _ = run_filter(tmp_path, hdr, hdr, pair(hdr, ORIGINAL_NAME), remapped)
    assert result[0] == 0
    assert retained == []


@pytest.mark.parametrize("mate_field", ["rnext", "pnext"])
def test_inconsistent_mate_metadata_cannot_pass(tmp_path, mate_field):
    hdr = header()
    remapped = pair(hdr, CANDIDATE_NAME)
    if mate_field == "rnext":
        remapped[0].next_reference_id = hdr.get_tid("chr2")
    else:
        remapped[0].next_reference_start = 300
    result, retained, _ = run_filter(tmp_path, hdr, hdr, pair(hdr, ORIGINAL_NAME), remapped)
    assert result[0] == 0
    assert retained == []
