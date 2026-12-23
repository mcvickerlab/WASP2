"""Tests for B3: Spliced-RNA fail-closed CIGAR N indel guard in combinatorics_indels.

Verifies the honest bulk RNA indel contract:
  1) Spliced RNA reads whose CIGAR N intron skips over an intronic indel stay untouched in keep.bam
     (0% intron-only loss, even when the intronic indel lies within 450 bp of an exon).
  2) Spliced RNA reads with CIGAR N whose aligned exon block overlaps an exonic indel fail closed
     cleanly under `excluded:spliced_n_cigar_overlapping_indel` (0 corrupted linear-flank swaps).
  3) Single-exon (unspliced) RNA reads overlapping an exonic indel proceed normally through Twin5p
     counterfactual remapping and counting.
"""

from __future__ import annotations

import json
from pathlib import Path

import pysam

from wasp2.combinatorics_indels import run_combinatorics_make_reads


def _make_seq(length: int, seed: int = 11) -> str:
    bases = "ACGT"
    out: list[str] = []
    x = seed
    for i in range(length):
        x = (1103515245 * x + 12345 + i * 19) & 0x7FFFFFFF
        b = bases[(x >> 16) & 3]
        if len(out) >= 2 and out[-1] == b and out[-2] == b:
            b = bases[((x >> 16) + 1) & 3]
        out.append(b)
    return "".join(out)


def test_spliced_rna_cigar_n_indel_guard_all_three_regimes(tmp_path: Path) -> None:
    base = _make_seq(8000, seed=505)
    # Gene layout:
    #   Exon 1: [1500, 1700)
    #   Intron 1: [1700, 2200) -> contains INTRONIC 5 bp deletion at pos0=1850 (within 450 bp of exons!)
    #   Exon 2: [2200, 2600)   -> contains EXONIC 5 bp deletion at pos0=2350
    #   Intron 2: [2600, 3100)
    #   Exon 3: [3100, 3400)
    intron_del_pos0 = 1850
    exon_del_pos0 = 2350
    del_ref = "ACGTAC"
    del_alt = "A"

    ref_seq = (
        base[:intron_del_pos0]
        + del_ref
        + base[intron_del_pos0 + len(del_ref) : exon_del_pos0]
        + del_ref
        + base[exon_del_pos0 + len(del_ref) :]
    )

    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chr1\n{ref_seq}\n", encoding="ascii")
    pysam.faidx(str(ref_fa))

    vcf = tmp_path / "indels.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=8000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"chr1\t{intron_del_pos0 + 1}\t.\t{del_ref}\t{del_alt}\t100\tPASS\t.\tGT\t0|1\n"
        f"chr1\t{exon_del_pos0 + 1}\t.\t{del_ref}\t{del_alt}\t100\tPASS\t.\tGT\t0|1\n",
        encoding="ascii",
    )

    bam_path = tmp_path / "rna_spliced.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 8000}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        # Case 1: Spliced pair whose CIGAR N skips over INTRONIC indel at 1850 (Exon 1 + Exon 2 before 2350)
        # Mate 1: 50M500N50M starting at 1650 -> covers [1650,1700) and [2200,2250) (skips 1850!)
        # Mate 2: 100M in Exon 2 [2210, 2310) (within 450 bp of 1850 and 2350, touches NEITHER indel!)
        r1 = pysam.AlignedSegment(out.header)
        r1.query_name = "intron_skip_pair"
        r1.flag = 99
        r1.reference_id = 0
        r1.reference_start = 1650
        r1.mapping_quality = 60
        r1.cigarstring = "50M500N50M"
        r1.query_sequence = ref_seq[1650:1700] + ref_seq[2200:2250]
        r1.query_qualities = pysam.qualitystring_to_array("I" * 100)
        r1.next_reference_id = 0
        r1.next_reference_start = 2210
        out.write(r1)

        r2 = pysam.AlignedSegment(out.header)
        r2.query_name = "intron_skip_pair"
        r2.flag = 147
        r2.reference_id = 0
        r2.reference_start = 2210
        r2.mapping_quality = 60
        r2.cigarstring = "100M"
        r2.query_sequence = ref_seq[2210:2310]
        r2.query_qualities = pysam.qualitystring_to_array("I" * 100)
        r2.next_reference_id = 0
        r2.next_reference_start = 1650
        out.write(r2)

        # Case 2: Spliced pair whose aligned Exon 2 block overlaps EXONIC indel at 2350 AND splices into Exon 3
        s1 = pysam.AlignedSegment(out.header)
        s1.query_name = "spliced_exonic_indel_pair"
        s1.flag = 99
        s1.reference_id = 0
        s1.reference_start = 2320
        s1.mapping_quality = 60
        s1.cigarstring = "100M"
        s1.query_sequence = ref_seq[2320:2420]
        s1.query_qualities = pysam.qualitystring_to_array("I" * 100)
        s1.next_reference_id = 0
        s1.next_reference_start = 2550
        out.write(s1)

        s2 = pysam.AlignedSegment(out.header)
        s2.query_name = "spliced_exonic_indel_pair"
        s2.flag = 147
        s2.reference_id = 0
        s2.reference_start = 2550
        s2.mapping_quality = 60
        s2.cigarstring = "50M500N50M"
        s2.query_sequence = ref_seq[2550:2600] + ref_seq[3100:3150]
        s2.query_qualities = pysam.qualitystring_to_array("I" * 100)
        s2.next_reference_id = 0
        s2.next_reference_start = 2320
        out.write(s2)

        # Case 3: Unspliced single-exon pair overlapping EXONIC indel at 2350 -> MUST be prepared!
        u1 = pysam.AlignedSegment(out.header)
        u1.query_name = "unspliced_exonic_indel_pair"
        u1.flag = 99
        u1.reference_id = 0
        u1.reference_start = 2310
        u1.mapping_quality = 60
        u1.cigarstring = "100M"
        u1.query_sequence = ref_seq[2310:2410]
        u1.query_qualities = pysam.qualitystring_to_array("I" * 100)
        u1.next_reference_id = 0
        u1.next_reference_start = 2360
        out.write(u1)

        u2 = pysam.AlignedSegment(out.header)
        u2.query_name = "unspliced_exonic_indel_pair"
        u2.flag = 147
        u2.reference_id = 0
        u2.reference_start = 2360
        u2.mapping_quality = 60
        u2.cigarstring = "100M"
        u2.query_sequence = ref_seq[2360:2460]
        u2.query_qualities = pysam.qualitystring_to_array("I" * 100)
        u2.next_reference_id = 0
        u2.next_reference_start = 2310
        out.write(u2)

    sorted_bam = tmp_path / "rna_spliced.sorted.bam"
    pysam.sort("-o", str(sorted_bam), str(bam_path))
    pysam.index(str(sorted_bam))

    out_dir = tmp_path / "out"
    bundle = run_combinatorics_make_reads(
        bam_file=str(sorted_bam),
        variant_file=str(vcf),
        reference=str(ref_fa),
        variants_mode="indel",
        samples=["S1"],
        out_dir=str(out_dir),
        bam_unclipped_fallback=True,
        threads=2,
    )

    assert (
        bundle["spliced_rna_indel_scope"]
        == "exonic_unspliced_supported_spliced_junction_fail_closed_guard"
    )

    # Case 1: intron_skip_pair MUST be untouched in keep.bam!
    with pysam.AlignmentFile(bundle["keep_bam"], "rb") as kp:
        kept_qnames = {r.query_name for r in kp.fetch(until_eof=True)}
    assert "intron_skip_pair" in kept_qnames

    # Case 2: spliced_exonic_indel_pair MUST fail closed cleanly (not in keep.bam, not prepared!)
    assert "spliced_exonic_indel_pair" not in kept_qnames
    prepared_qnames = {e["qname"] for e in bundle["bound_indel_fragments"]}
    assert "spliced_exonic_indel_pair" not in prepared_qnames
    assert bundle["step1_dispositions"].get("excluded:spliced_n_cigar_overlapping_indel") == 1

    # Case 3: unspliced_exonic_indel_pair MUST be prepared normally!
    assert "unspliced_exonic_indel_pair" in prepared_qnames

    audit_path = out_dir / f"{sorted_bam.stem}.combinatorics_make_reads_audit.json"
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    assert (
        audit["spliced_rna_indel_scope"]
        == "exonic_unspliced_supported_spliced_junction_fail_closed_guard"
    )
