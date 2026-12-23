"""Small direct-evidence unit cases, independent of the study panels."""

import pysam
import pytest

from counting.indel_context import context_site, count_direct

LEFT = "TGCACGATCTGAGTTACCGGTATACAGTGACTTCGACCAA"
RIGHT = "GTGTGTGTGTCGATCGCCTTAACGTTAGAGATCATGGCCG"
SITE = ("chrT", 101, "A", "AGT", [(LEFT, RIGHT)])
REF = LEFT[-18:] + "A" + RIGHT[:15]
ALT = LEFT[-18:] + "AGT" + RIGHT[:15]


def bam(tmp_path, rows):
    path = str(tmp_path / "input.bam")
    header = {"SQ": [{"SN": "chrT", "LN": 250}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for qname, bases, cigar, flag, group, qual in rows:
            rec = pysam.AlignedSegment()
            rec.query_name = qname
            rec.query_sequence = bases
            rec.flag = flag
            rec.reference_id = 0
            rec.reference_start = 82
            rec.mapping_quality = 50
            rec.cigarstring = cigar
            rec.query_qualities = [qual] * len(bases)
            rec.set_tag("RG", group)
            out.write(rec)
    pysam.index(path)
    return path


def read(bases, cigar=None, flag=0, group="one", qual=35):
    return "test", bases, cigar or f"{len(bases)}M", flag, group, qual


@pytest.mark.parametrize("flag", [0, 16])
@pytest.mark.parametrize("cigar", ["19M2I15M", "25M2I9M", "24M12S"])
def test_equivalent_and_clipped(tmp_path, flag, cigar):
    _, calls = count_direct(bam(tmp_path, [read(ALT, cigar, flag)]), [SITE])
    assert calls[0][3] == "ALT"


@pytest.mark.parametrize("n", [19, 22, 29])
def test_anchor_or_repeat_only(tmp_path, n):
    assert REF[:n] == ALT[:n]
    _, calls = count_direct(bam(tmp_path, [read(ALT[:n])]), [SITE])
    assert calls[0][3] == "AMBIGUOUS"


@pytest.mark.parametrize("reverse", [False, True])
def test_group_identity_conflict_and_flags(tmp_path, reverse):
    rows = [read(REF, flag=65), read(ALT, flag=129)]
    rows += [read(REF, flag=flag, group="two") for flag in (65, 129)]
    rows += [read(ALT, flag=flag, group="two") for flag in (256, 512, 1024, 2048)]
    if reverse:
        rows.reverse()
    counts, calls = count_direct(bam(tmp_path, rows), [SITE])
    assert counts == [{"AMBIGUOUS": 1, "REF": 1}]
    assert calls[0][-1] == "conflicting_mates"


def test_mate_supplies_evidence(tmp_path):
    rows = [read(REF[:19], flag=65), read(ALT, flag=129)]
    assert count_direct(bam(tmp_path, rows), [SITE])[0] == [{"ALT": 1}]


def test_missing_quality_or_malformed_identity(tmp_path):
    rows = [read(REF, qual=255), read(ALT, flag=1, group="two")]
    assert count_direct(bam(tmp_path, rows), [SITE], 20)[0] == [{"INSUFFICIENT": 2}]


def test_unphased_and_multiallelic_neighbors():
    s = LEFT + "A" + RIGHT
    sites = [(99, s[38], "G,T", "2|1"), (103, s[42], "A", "0/1")]
    flanks = context_site("chrT", 101, "A", "AGT", 61, s, sites)[-1]
    assert {(l[-2], r[1]) for l, r in flanks} == {("T", "T"), ("G", "T"), ("T", "A"), ("G", "A")}


@pytest.mark.parametrize("bad", [(101, "A", "T", "0|1"), (99, "A", "G", "2|0")])
def test_invalid_context(bad):
    with pytest.raises(ValueError):
        context_site("chrT", 101, "A", "AGT", 61, LEFT + "A" + RIGHT, [bad])


def test_deletion_equivalence(tmp_path):
    site = ("chrT", 101, "AGT", "A", [(LEFT, RIGHT)])
    for cigar in ("19M2D15M", "25M2D9M"):
        assert count_direct(bam(tmp_path, [read(REF, cigar)]), [site])[0] == [{"ALT": 1}]


@pytest.mark.parametrize("deletion", [False, True])
@pytest.mark.parametrize("left,right,usable", [(20, 17, True), (19, 17, False), (20, 16, False)])
def test_both_alleles_require_complete_comparisons(tmp_path, deletion, left, right, usable):
    # Both query sequences fit their own templates with 18 + 15 flanking bases.
    # The longer query needs another two bases to compare from either end.
    alleles = ("AGT", "A") if deletion else ("A", "AGT")
    site = (*SITE[:2], *alleles, [(LEFT, RIGHT), (LEFT[-left:], RIGHT[:right])])
    short = "19M2D15M" if deletion else "34M"
    long = "36M" if deletion else "19M2I15M"
    rows = [
        read(REF, short, group="short"),
        read(ALT, long, flag=16, group="long"),
        read(REF, short, flag=65, group="pair"),
        read(ALT, long, flag=129, group="pair"),
    ]
    counts, calls = count_direct(bam(tmp_path, rows), [site])
    if not usable:
        assert counts == [{"INSUFFICIENT": 3}]
        return
    assert counts == [{"REF": 1, "ALT": 1, "AMBIGUOUS": 1}]
    assert {group: state for _, group, _, state, _ in calls} == {
        "short": "ALT" if deletion else "REF",
        "long": "REF" if deletion else "ALT",
        "pair": "AMBIGUOUS",
    }


@pytest.mark.parametrize("span,expected", [(510, {"REF": 1, "ALT": 1}), (512, {"INSUFFICIENT": 2})])
def test_clipped_pair_at_query_limit(tmp_path, span, expected):
    site = (*SITE[:4], [(LEFT.rjust(600, "A"), RIGHT[:15].ljust(600, "C"))])
    tail = "C" * (span - len(REF))
    rows = [
        read(REF + tail, f"34M{len(tail)}S", group="short"),
        read(ALT + tail, f"19M2I15M{len(tail)}S", group="long"),
    ]
    assert count_direct(bam(tmp_path, rows), [site])[0] == [expected]


def test_short_flanks_do_not_resolve_repeat_or_low_quality(tmp_path):
    site = (*SITE[:4], [(LEFT[-20:], RIGHT[:17])])
    rows = [read(REF[:29]), read(ALT, "19M2I15M", group="low", qual=10)]
    counts, _ = count_direct(bam(tmp_path, rows), [site], 20)
    assert counts == [{"AMBIGUOUS": 1, "INSUFFICIENT": 1}]


def test_trace_optional_and_duplicate_records(tmp_path):
    rows = [read(ALT), read(ALT), read(REF, group="other")]
    path = bam(tmp_path, rows)
    counts, calls = count_direct(path, [SITE], trace=False)
    assert counts == [{"REF": 1, "ALT": 1}] and not calls
    assert count_direct(path, [SITE])[0] == counts


def test_linked_marker_is_not_direct(tmp_path):
    marker = "G" if LEFT[-3] != "G" else "T"
    background = LEFT[:-3] + marker + LEFT[-2:]
    target = (*SITE[:4], [(LEFT, RIGHT), (background, RIGHT)])
    obs = background[-18:] + "A" + RIGHT[:5]
    assert count_direct(bam(tmp_path, [read(obs)]), [target])[0] == [{"AMBIGUOUS": 1}]


def test_independent_background_labels(tmp_path):
    s = LEFT + "A" + RIGHT
    marker = "G" if LEFT[-3] != "G" else "T"
    v = (98, LEFT[-3], marker)
    x, y = [context_site("chrT", 101, "A", "AGT", 61, s, [(*v, gt)]) for gt in ("1|0", "0|1")]
    assert x == y
    assert count_direct(bam(tmp_path, [read(ALT)]), [x])[0] == [{"ALT": 1}]


def test_separate_sample_window(tmp_path):
    from counting.indel_context import prepare_vcf_sites

    fa = str(tmp_path / "seq.fa")
    with open(fa, "w") as f:
        f.write(">chrT\n" + "C" * 60 + LEFT + "A" + RIGHT + "\n")
    pysam.faidx(fa)
    target = SITE[:4]

    def prepare(rows, targets=(target,), **kwargs):
        fn = str(tmp_path / "context.vcf")
        with open(fn, "w") as f:
            f.write("##fileformat=VCFv4.2\n##contig=<ID=chrT>\n")
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            f.write('##FILTER=<ID=low,Description="Low confidence">\n')
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tD\n")
            for gt, flag in rows:
                f.write(f"chrT\t100\t.\tA\tAC\t.\t{flag}\t.\tGT\t{gt}\n")
            f.write("chrT\t101\t.\tA\tAGT\t.\tPASS\t.\tGT\t0/1\n")
        vcf = pysam.tabix_index(fn, preset="vcf", force=True)
        with pysam.FastaFile(fa) as ref, pysam.VariantFile(vcf) as bg:
            return prepare_vcf_sites(targets, ref, bg, "D", **kwargs)

    full = [("1|1", "PASS")]
    assert prepare(full)[0] == []
    sites, log = prepare(full, complete=True)
    assert sites[0][-1] == [("C" * 60 + LEFT + "C", RIGHT)]
    missing = ("unknown", *target[1:])
    outside = ("chrT", 0, "A", "AGT")
    batch, audit = prepare(full, [missing, outside, target], complete=True)
    assert batch == sites and audit[target] == log[target]
    assert audit[missing]["index"] is None and "contig absent" in audit[missing]["status"]
    assert audit[outside]["index"] is None and "outside" in audit[outside]["status"]
    with pytest.raises(ValueError, match="flank"):
        prepare(full, complete=True, flank=-1)
    assert "overlapping" in prepare(full * 2, complete=True)[1][target]["status"]
    pins = {target: log[target]["digest"]}
    assert prepare(full, complete=True, manifest=pins)[0] == sites
    for rows in ([], [("0|1", "PASS")]):
        rejected, status = prepare(rows, complete=True, manifest=pins)
        assert not rejected and "changed" in status[target]["status"]
    assert not prepare(full, complete=True, manifest={})[0]
    for row in [("./.", "PASS"), ("1|1", "low")]:
        assert not prepare([row], complete=True)[0]


def test_background_cap_and_phase_sets(tmp_path):
    from counting.indel_context import prepare_site

    focal = (101, "A", "AGT", "0|1", 1)
    neighbors = [(61 + i, x, "T" if x != "T" else "G", "0/1", None) for i, x in enumerate(LEFT[:7])]

    def paths(records):
        return prepare_site(SITE[:4], 61, LEFT + "A" + RIGHT, records, complete=True)[0]

    site = paths([focal] + neighbors[:6])
    assert len(site[-1]) == 64
    assert count_direct(bam(tmp_path, [read(ALT)]), [site])[0] == [{"ALT": 1}]
    with pytest.raises(ValueError, match="too many"):
        paths([focal] + neighbors)
    with pytest.raises(ValueError, match="too many distinct"):
        paths([focal, (*neighbors[0][:3], "0|1", 1), *neighbors[1:]])
    for records in ([], [focal, focal], [(101, "A", "AGT", "1/1", 1)]):
        with pytest.raises(ValueError, match="focal"):
            paths(records)
    a, b = neighbors[:2]
    phase = [focal, (*a[:3], "0|1", 1)]
    assert len(paths(phase + [(*b[:3], "0|1", 1)])[-1]) == 2
    assert len(paths(phase + [(*b[:3], "0|1", 2)])[-1]) == 4


def test_native_count_order_and_trace_default(tmp_path):
    from wasp2_rust import BamCounter

    path = bam(tmp_path, [read(ALT), read("C" * len(REF), group="other")])
    counter = BamCounter(path)
    expected = [[0, 1, 0, 1, 0]]
    assert counter.count_indels_context([SITE]) == (expected, [])
    raw, trace = counter.count_indels_context([SITE], trace=True)
    assert raw == expected
    assert trace == [
        (0, "one", "test", "ALT", "direct_context"),
        (0, "other", "test", "OTHER", "neither_template"),
    ]


@pytest.mark.parametrize("deletion", [False, True])
@pytest.mark.parametrize("length", [16, 17, 19])
def test_shared_upstream_insertion_keeps_focal_eligibility_symmetric(tmp_path, deletion, length):
    left = LEFT[-20:-8] + "TA" + LEFT[-8:]
    alleles = ("AGT", "A") if deletion else ("A", "AGT")
    site = (*SITE[:2], *alleles, [(left, RIGHT[:length])])
    short = "10M2I9M2D15M" if deletion else "10M2I24M"
    long = "10M2I26M" if deletion else "10M2I9M2I15M"
    rows = [
        read(left[-20:] + allele + RIGHT[:15], cigar, group=group)
        for allele, cigar, group in [("A", short, "short"), ("AGT", long, "long")]
    ]
    counts, _ = count_direct(bam(tmp_path, rows), [site])
    assert counts == ([{"INSUFFICIENT": 2}] if length < 17 else [{"REF": 1, "ALT": 1}])


@pytest.mark.parametrize("cigar", ["19M2I15M", "24M12S", "36M"])
@pytest.mark.parametrize("left,right", [(20, 17), (19, 17), (20, 16)])
def test_clipped_insertion_preserves_mate_conflict_at_boundary(tmp_path, cigar, left, right):
    site = (*SITE[:4], [(LEFT[-left:], RIGHT[:right])])
    rows = [read(REF, flag=65), read(ALT, cigar, flag=129)]
    state = "AMBIGUOUS" if (left, right) == (20, 17) else "INSUFFICIENT"
    assert count_direct(bam(tmp_path, rows), [site])[0] == [{state: 1}]
