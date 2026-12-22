"""Unit and integration tests for strict GRCh38 `.alt`-contig projection guard."""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import pysam
import pytest
from typer.testing import CliRunner

from mapping.__main__ import app as map_app
from wasp2.alt_projection import (
    DEFAULT_ALT_PROJECTION_FLANK_BP,
    AltProjectionIndex,
    discover_alt_file,
    parse_decoy_label,
)
from wasp2.combinatorics_indels import (
    rc_seq,
    run_combinatorics_filter_remapped,
    run_combinatorics_make_reads,
)

runner = CliRunner()


def _make_seq(length: int, seed: int) -> str:
    x = seed ^ 0x9E3779B97F4A7C15
    bases = "ACGT"
    out = []
    for _ in range(length):
        x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
        x ^= (x >> 7) & 0xFFFFFFFFFFFFFFFF
        x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
        out.append(bases[x & 3])
    return "".join(out)


def _write_indexed_fasta(fasta_path: Path, contigs: dict[str, str]) -> dict[str, int]:
    with fasta_path.open("w", encoding="ascii") as wf:
        for name, seq in contigs.items():
            wf.write(f">{name}\n{seq}\n")
    pysam.faidx(str(fasta_path))
    return {name: len(seq) for name, seq in contigs.items()}


def _write_fastq_pairs(
    fq1: Path,
    fq2: Path,
    pairs: list[tuple[str, str, str]],
    qual_char: str = "I",
) -> None:
    with fq1.open("w", encoding="ascii") as w1, fq2.open("w", encoding="ascii") as w2:
        for qn, r1, r2 in pairs:
            w1.write(f"@{qn}\n{r1}\n+\n{qual_char * len(r1)}\n")
            w2.write(f"@{qn}\n{r2}\n+\n{qual_char * len(r2)}\n")


def _read_fq(path: Path) -> list[tuple[str, str, str]]:
    lines = path.read_text(encoding="ascii").splitlines()
    out: list[tuple[str, str, str]] = []
    for i in range(0, len(lines), 4):
        qn = lines[i][1:].split()[0]
        if qn.endswith(("/1", "/2")):
            qn = qn[:-2]
        out.append((qn, lines[i + 1], lines[i + 3]))
    return out


def _write_paired_bam(
    out_bam: Path,
    contigs: dict[str, str],
    records: list[dict],
) -> None:
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": k, "LN": len(v)} for k, v in contigs.items()],
        }
    )
    unsorted = out_bam.with_suffix(".unsorted.bam")
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as wb:
        for spec in records:
            a = pysam.AlignedSegment(header)
            a.query_name = spec["qname"]
            a.query_sequence = spec["seq"]
            a.flag = spec["flag"]
            a.reference_id = header.get_tid(spec["chrom"])
            a.reference_start = spec["pos0"]
            a.mapping_quality = spec.get("mapq", 60)
            a.cigarstring = spec["cigar"]
            a.query_qualities = pysam.qualitystring_to_array(spec["qual"])
            a.next_reference_id = header.get_tid(spec.get("mate_chrom", spec["chrom"]))
            a.next_reference_start = spec["mate_pos0"]
            a.template_length = spec.get("tlen", 0)
            for tag_k, tag_v in spec.get("tags", {}).items():
                if isinstance(tag_v, int):
                    a.set_tag(tag_k, tag_v, value_type="i")
                else:
                    a.set_tag(tag_k, str(tag_v), value_type="Z")
            wb.write(a)
    pysam.sort("-o", str(out_bam), str(unsorted))
    unsorted.unlink(missing_ok=True)
    pysam.index(str(out_bam))


# ---------------------------------------------------------------------------
# Unit tests for AltProjectionIndex & helpers
# ---------------------------------------------------------------------------


def test_parse_decoy_label_and_discover_alt_file(tmp_path: Path) -> None:
    assert parse_decoy_label("chr21_KI270873v1_alt:101-500") == (
        "chr21_KI270873v1_alt",
        100,
        500,
    )
    assert parse_decoy_label("chr1:1-1") == ("chr1", 0, 1)
    assert parse_decoy_label("bad_label") is None
    assert parse_decoy_label("chr1:0-10") is None
    assert parse_decoy_label("chr1:20-10") is None
    assert parse_decoy_label("chr1:a-b") is None

    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(">chr1\nACGT\n", encoding="ascii")
    assert discover_alt_file(ref_fa, None) is None

    with pytest.raises(FileNotFoundError):
        discover_alt_file(ref_fa, tmp_path / "missing.alt")

    auto_alt = tmp_path / "ref.fa.alt"
    auto_alt.write_text("@SQ\tSN:chr1\tLN:4\n", encoding="ascii")
    assert discover_alt_file(ref_fa, None) == auto_alt.resolve()

    custom_alt = tmp_path / "custom.alt"
    custom_alt.write_text("@SQ\tSN:chr1\tLN:4\n", encoding="ascii")
    assert discover_alt_file(ref_fa, custom_alt) == custom_alt.resolve()


def test_unit_true_alt_forward_and_reverse_projection(tmp_path: Path) -> None:
    chr21 = _make_seq(3000, seed=11)
    # Forward ALT contig with a large ungapped block [0..1400) mirroring chr21[500..1900)
    # plus a distant 1D gap outside the focal window (like real GRCh38 chr21_KI270873v1_alt):
    fwd_alt = chr21[500:1900] + chr21[1901:2101]
    # Reverse-strand ALT contig matching rc(chr21[500:1900]):
    rev_alt = rc_seq(chr21[500:1900])

    ref_fa = tmp_path / "ref.fa"
    lens = _write_indexed_fasta(
        ref_fa,
        {
            "chr21": chr21,
            "chr21_KI270873v1_alt": fwd_alt,
            "chr21_KI270873v1_rev_alt": rev_alt,
        },
    )
    alt_sam = tmp_path / "ref.fa.alt"
    alt_sam.write_text(
        "@HD\tVN:1.6\n"
        "chr21_KI270873v1_alt\t0\tchr21\t501\t255\t1400M1D200M\t*\t0\t0\t*\t*\n"
        "chr21_KI270873v1_rev_alt\t16\tchr21\t501\t255\t1400M\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    idx = AltProjectionIndex.from_alt_file(alt_sam, lens)
    assert not idx.file_corrupt
    assert idx.valid_alt_contig_count == 2

    focal_pos0 = 1200
    focal_ref = chr21[focal_pos0 : focal_pos0 + 2]

    with pysam.FastaFile(str(ref_fa)) as fa:
        # Forward window on chr21_KI270873v1_alt: [500, 900) -> chr21[1000, 1400)
        res_fwd = idx.verify_window(
            "chr21_KI270873v1_alt",
            500,
            900,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert res_fwd.verified and res_fwd.reason == "verified"
        assert res_fwd.projection is not None
        assert (
            res_fwd.projection.primary_chrom,
            res_fwd.projection.primary_start0,
            res_fwd.projection.primary_end0,
            res_fwd.projection.is_reverse,
        ) == ("chr21", 1000, 1400, False)

        # Reverse window on chr21_KI270873v1_rev_alt: [500, 900) -> query [500, 900) -> chr21[1000, 1400)
        res_rev = idx.verify_window(
            "chr21_KI270873v1_rev_alt",
            500,
            900,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert res_rev.verified and res_rev.reason == "verified"
        assert res_rev.projection is not None
        assert (
            res_rev.projection.primary_chrom,
            res_rev.projection.primary_start0,
            res_rev.projection.primary_end0,
            res_rev.projection.is_reverse,
        ) == ("chr21", 1000, 1400, True)


def test_unit_gapped_multihit_partial_flank_wrong_strand_mismatch_rejected(tmp_path: Path) -> None:
    chr21 = _make_seq(3000, seed=29)
    chr22 = _make_seq(3000, seed=31)
    # Plant N base in a region of chr21 to test non-ACGT rejection:
    chr21_with_n = chr21[:2400] + "N" + chr21[2401:]
    base_slice = chr21[500:1500]  # 1000 bp

    # 1 bp insertion inside window at alt offset 500
    ins_alt = base_slice[:500] + "A" + base_slice[500:]
    # 1 bp deletion inside window at alt offset 500
    del_alt = base_slice[:500] + base_slice[501:]
    # 1 bp SNP mismatch inside window at alt offset 480
    flip = "C" if base_slice[480] != "C" else "G"
    snp_alt = base_slice[:480] + flip + base_slice[481:]
    # N-containing identical slice
    n_alt = chr21_with_n[2200:2600]

    ref_fa = tmp_path / "ref.fa"
    lens = _write_indexed_fasta(
        ref_fa,
        {
            "chr21": chr21_with_n,
            "chr22": chr22,
            "chr21_ok_alt": base_slice,
            "chr21_ins_alt": ins_alt,
            "chr21_del_alt": del_alt,
            "chr21_multi_alt": base_slice,
            "chr21_supp_alt": base_slice,
            "chr21_wrongstrand_alt": base_slice,
            "chr21_wrongchrom_alt": base_slice,
            "chr21_snp_alt": snp_alt,
            "chr21_nbase_alt": n_alt,
            "chr21_badlen_alt": base_slice,
            "chr21_xop_alt": base_slice,
        },
    )
    alt_sam = tmp_path / "ref.fa.alt"
    alt_sam.write_text(
        "@HD\tVN:1.6\n"
        "chr21_ok_alt\t0\tchr21\t501\t255\t1000M\t*\t0\t0\t*\t*\n"
        "chr21_ins_alt\t0\tchr21\t501\t255\t500M1I500M\t*\t0\t0\t*\t*\n"
        "chr21_del_alt\t0\tchr21\t501\t255\t500M1D499M\t*\t0\t0\t*\t*\n"
        "chr21_multi_alt\t0\tchr21\t501\t255\t1000M\t*\t0\t0\t*\t*\n"
        "chr21_multi_alt\t0\tchr21\t601\t255\t1000M\t*\t0\t0\t*\t*\n"
        "chr21_supp_alt\t0\tchr21\t501\t255\t1000M\t*\t0\t0\t*\t*\n"
        "chr21_supp_alt\t2048\tchr21\t501\t255\t500S500M\t*\t0\t0\t*\t*\n"
        "chr21_wrongstrand_alt\t16\tchr21\t501\t255\t1000M\t*\t0\t0\t*\t*\n"
        "chr21_wrongchrom_alt\t0\tchr22\t501\t255\t1000M\t*\t0\t0\t*\t*\n"
        "chr21_snp_alt\t0\tchr21\t501\t255\t1000M\t*\t0\t0\t*\t*\n"
        "chr21_nbase_alt\t0\tchr21\t2201\t255\t400M\t*\t0\t0\t*\t*\n"
        "chr21_badlen_alt\t0\tchr21\t501\t255\t999M\t*\t0\t0\t*\t*\n"
        "chr21_xop_alt\t0\tchr21\t501\t255\t499=1X500=\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    idx = AltProjectionIndex.from_alt_file(alt_sam, lens)
    focal_pos0 = 1000
    focal_ref = chr21[focal_pos0 : focal_pos0 + 2]

    with pysam.FastaFile(str(ref_fa)) as fa:
        # Gapped I / D / X rejected:
        r_ins = idx.verify_window(
            "chr21_ins_alt",
            300,
            700,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not r_ins.verified and r_ins.reason == "gapped_or_unprojected"

        r_del = idx.verify_window(
            "chr21_del_alt",
            300,
            700,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not r_del.verified and r_del.reason == "gapped_or_unprojected"

        r_x = idx.verify_window(
            "chr21_xop_alt",
            300,
            700,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not r_x.verified and r_x.reason == "gapped_or_unprojected"

        # Multi-hit / supplementary / bad CIGAR length rejected:
        for bad_ctg in ("chr21_multi_alt", "chr21_supp_alt", "chr21_badlen_alt"):
            r_amb = idx.verify_window(
                bad_ctg,
                300,
                700,
                focal_chrom="chr21",
                focal_pos0=focal_pos0,
                focal_ref=focal_ref,
                fasta=fa,
            )
            assert not r_amb.verified and r_amb.reason == "ambiguous_or_multihit_alt"

        # Wrong strand rejected:
        r_str = idx.verify_window(
            "chr21_wrongstrand_alt",
            300,
            700,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not r_str.verified and r_str.reason == "sequence_mismatch"

        # Wrong chrom rejected:
        r_ch = idx.verify_window(
            "chr21_wrongchrom_alt",
            300,
            700,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not r_ch.verified and r_ch.reason == "wrong_chrom"

        # Sequence mismatch rejected:
        r_snp = idx.verify_window(
            "chr21_snp_alt",
            300,
            700,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not r_snp.verified and r_snp.reason == "sequence_mismatch"

        # Non-ACGT reference rejected even when ALT matches:
        r_n = idx.verify_window(
            "chr21_nbase_alt",
            0,
            400,
            focal_chrom="chr21",
            focal_pos0=2350,
            focal_ref=chr21_with_n[2350:2352],
            fasta=fa,
        )
        assert not r_n.verified and r_n.reason == "non_acgt_reference"

        # Partial flank (< ±25 bp) rejected; exact ±25 bp verified:
        flank = DEFAULT_ALT_PROJECTION_FLANK_BP
        assert flank == 25
        # focal_pos0=1000 corresponds to alt offset 500; len(focal_ref)=2 -> [500, 502)
        r_left_short = idx.verify_window(
            "chr21_ok_alt",
            500 - (flank - 1),
            502 + flank,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not r_left_short.verified and r_left_short.reason == "insufficient_flank"

        r_right_short = idx.verify_window(
            "chr21_ok_alt",
            500 - flank,
            502 + (flank - 1),
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not r_right_short.verified and r_right_short.reason == "insufficient_flank"

        r_exact = idx.verify_window(
            "chr21_ok_alt",
            500 - flank,
            502 + flank,
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert r_exact.verified and r_exact.reason == "verified"

        # Mixed ALT + non-ALT primary competitor rejected:
        ok_mixed, rsn_mixed = idx.verify_competitor_set(
            decoy_labels=["chr21_ok_alt:301-700", "chr22:101-500"],
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not ok_mixed and rsn_mixed == "non_alt_contig"

        # Mixed valid ALT + off-focal ALT competitor rejected:
        ok_two_alt, rsn_two_alt = idx.verify_competitor_set(
            decoy_labels=["chr21_ok_alt:301-700", "chr21_ok_alt:1-200"],
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not ok_two_alt and rsn_two_alt == "insufficient_flank"

    # Corrupt / unparseable `.alt` file fails closed for ALL contigs:
    corrupt_sam = tmp_path / "corrupt.alt"
    corrupt_sam.write_text(
        "chr21_ok_alt\t0\tchr21\t501\t255\t1000M\t*\t0\t0\t*\t*\nNOT_A_VALID_SAM_LINE\n",
        encoding="ascii",
    )
    bad_idx = AltProjectionIndex.from_alt_file(corrupt_sam, lens)
    assert bad_idx.file_corrupt
    with pysam.FastaFile(str(ref_fa)) as fa:
        ok_bad, rsn_bad = bad_idx.verify_competitor_set(
            decoy_labels=["chr21_ok_alt:301-700"],
            focal_chrom="chr21",
            focal_pos0=focal_pos0,
            focal_ref=focal_ref,
            fasta=fa,
        )
        assert not ok_bad and rsn_bad == "corrupt_alt_file"


# ---------------------------------------------------------------------------
# End-to-end integration fixture & tests (`make-reads` -> `filter-remapped`)
# ---------------------------------------------------------------------------


def _build_alt_indel_scenario(
    work_dir: Path,
    *,
    alt_contig_seq: str | None = None,
    extra_contigs: dict[str, str] | None = None,
    orig_xa_mode: str = "alt_only",
    remap_xa_mode: str = "alt_only",
    remap_mapq0_no_xa: bool = False,
) -> dict[str, Path | str | int]:
    """Create a complete synthetic paired-end indel dataset with ALT-contig XA hits."""
    work_dir.mkdir(parents=True, exist_ok=True)
    chr21 = _make_seq(5500, seed=701)
    # Focal 1-bp deletion at pos0=1500 (`chr21:1501:<REF2>:<REF1>`, mimicking chr21:17700044:CA:C):
    focal_pos0 = 1500
    focal_ref = chr21[focal_pos0 : focal_pos0 + 2]
    focal_alt = chr21[focal_pos0]
    locus_id = f"chr21:{focal_pos0 + 1}:{focal_ref}:{focal_alt}"

    # ALT contig mirrors chr21[500:3500] (length 3000 ungapped block, well past MAX_DECOY_PAIR_SPAN_BP + DECOY_PAD_BP)
    # + 1D distant tail [3501:3701] (total 3200 bp, mirroring real GRCh38 chr21_KI270873v1_alt):
    alt_name = "chr21_KI270873v1_alt"
    alt_offset0 = 500
    if alt_contig_seq is None:
        alt_contig_seq = chr21[alt_offset0:3500] + chr21[3501:3701]

    # Genuine non-ALT primary paralog on chr5 copying chr21[1000:2000]:
    chr5 = _make_seq(500, seed=709) + chr21[1000:2000] + _make_seq(500, seed=713)

    contigs: dict[str, str] = {
        "chr21": chr21,
        alt_name: alt_contig_seq,
        "chr5": chr5,
    }
    if extra_contigs:
        contigs.update(extra_contigs)

    ref_fa = work_dir / "ref.fa"
    _write_indexed_fasta(ref_fa, contigs)

    vcf_path = work_dir / "donor.vcf"
    contig_hdr = "".join(f"##contig=<ID={k},length={len(v)}>\n" for k, v in contigs.items())
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        f"{contig_hdr}"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDONOR1\n"
        f"chr21\t{focal_pos0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n",
        encoding="utf-8",
    )

    # Build REF and ALT paired-end fragments spanning focal_pos0=1500:
    # R1: 100 bp starting at chr21:1460 (covers 1500..1502 cleanly in the middle)
    # R2: 100 bp reverse mate ending at chr21:1740 (insert size 280 bp)
    r1_pos0 = 1460
    r2_pos0 = 1640
    ref_r1 = chr21[r1_pos0 : r1_pos0 + 100]
    ref_r2 = rc_seq(chr21[r2_pos0 : r2_pos0 + 100])
    # ALT haplotype deletes base at focal_pos0 + 1 (1501):
    alt_hap = chr21[: focal_pos0 + 1] + chr21[focal_pos0 + 2 :]
    alt_r1 = alt_hap[r1_pos0 : r1_pos0 + 100]
    alt_r2 = rc_seq(alt_hap[r2_pos0 - 1 : r2_pos0 + 99])

    fq1 = work_dir / "orig_r1.fq"
    fq2 = work_dir / "orig_r2.fq"
    _write_fastq_pairs(
        fq1,
        fq2,
        [
            ("frag_ref", ref_r1, ref_r2),
            ("frag_alt", alt_r1, alt_r2),
        ],
    )

    def _xa_for_pos(p0: int, is_rev: bool, mode: str) -> str | None:
        strand = "-" if is_rev else "+"
        alt_p1 = (p0 - alt_offset0) + 1
        chr5_p1 = (p0 - 1000) + 500 + 1
        if mode == "alt_only":
            return f"{alt_name},{strand}{alt_p1},100M,0;"
        if mode == "mixed_alt_and_chr5":
            return f"{alt_name},{strand}{alt_p1},100M,0;chr5,{strand}{chr5_p1},100M,0;"
        if mode == "none":
            return None
        raise ValueError(mode)

    orig_recs: list[dict] = []
    for qn, s1, s2, cig1 in (
        ("frag_ref", ref_r1, ref_r2, "100M"),
        ("frag_alt", alt_r1, alt_r2, "41M1D59M"),
    ):
        tags1: dict[str, str | int] = {"AS": 100, "XS": 100}
        tags2: dict[str, str | int] = {"AS": 100, "XS": 100}
        xa1 = _xa_for_pos(r1_pos0, False, orig_xa_mode)
        xa2 = _xa_for_pos(r2_pos0, True, orig_xa_mode)
        if xa1 is not None:
            tags1["XA"] = xa1
        if xa2 is not None:
            tags2["XA"] = xa2
        orig_recs.append(
            {
                "qname": qn,
                "seq": s1,
                "qual": "I" * len(s1),
                "flag": 0x1 | 0x2 | 0x20 | 0x40,
                "chrom": "chr21",
                "pos0": r1_pos0,
                "mapq": 0 if xa1 is not None else 60,
                "cigar": cig1,
                "mate_pos0": r2_pos0,
                "tlen": (r2_pos0 + 100) - r1_pos0,
                "tags": tags1,
            }
        )
        orig_recs.append(
            {
                "qname": qn,
                "seq": rc_seq(s2),
                "qual": "I" * len(s2),
                "flag": 0x1 | 0x2 | 0x10 | 0x80,
                "chrom": "chr21",
                "pos0": r2_pos0,
                "mapq": 0 if xa2 is not None else 60,
                "cigar": "100M",
                "mate_pos0": r1_pos0,
                "tlen": -((r2_pos0 + 100) - r1_pos0),
                "tags": tags2,
            }
        )

    orig_bam = work_dir / "orig.bam"
    _write_paired_bam(orig_bam, contigs, orig_recs)

    out_dir = work_dir / "remap_out"
    bundle = run_combinatorics_make_reads(
        bam_file=str(orig_bam),
        variant_file=str(vcf_path),
        reference=str(ref_fa),
        variants_mode="indel",
        samples=["DONOR1"],
        out_dir=str(out_dir),
        fastq_r1=str(fq1),
        fastq_r2=str(fq2),
        indel_constructor="twin5p",
        indel_background_policy="marginalized",
    )

    # Build remapped BAM for every query emitted by make-reads:
    remap_recs: list[dict] = []
    recs1 = _read_fq(Path(bundle["remap_fq1"]))
    recs2 = _read_fq(Path(bundle["remap_fq2"]))
    for (qn1, s1, q1), (qn2, s2, q2) in zip(recs1, recs2):
        assert qn1 == qn2
        tags1 = {"AS": 100, "XS": 100}
        tags2 = {"AS": 100, "XS": 100}
        if not remap_mapq0_no_xa:
            xa1 = _xa_for_pos(r1_pos0, False, remap_xa_mode)
            xa2 = _xa_for_pos(r2_pos0, True, remap_xa_mode)
            if xa1 is not None:
                tags1["XA"] = xa1
            if xa2 is not None:
                tags2["XA"] = xa2
        remap_recs.append(
            {
                "qname": qn1,
                "seq": s1,
                "qual": q1,
                "flag": 0x1 | 0x2 | 0x20 | 0x40,
                "chrom": "chr21",
                "pos0": r1_pos0,
                "mapq": 0 if (remap_mapq0_no_xa or remap_xa_mode != "none") else 60,
                "cigar": f"{len(s1)}M",
                "mate_pos0": r2_pos0,
                "tlen": (r2_pos0 + len(s2)) - r1_pos0,
                "tags": tags1,
            }
        )
        remap_recs.append(
            {
                "qname": qn2,
                "seq": rc_seq(s2),
                "qual": q2[::-1],
                "flag": 0x1 | 0x2 | 0x10 | 0x80,
                "chrom": "chr21",
                "pos0": r2_pos0,
                "mapq": 0 if (remap_mapq0_no_xa or remap_xa_mode != "none") else 60,
                "cigar": f"{len(s2)}M",
                "mate_pos0": r1_pos0,
                "tlen": -((r2_pos0 + len(s2)) - r1_pos0),
                "tags": tags2,
            }
        )

    remapped_bam = work_dir / "remapped.bam"
    _write_paired_bam(remapped_bam, contigs, remap_recs)

    return {
        "ref_fa": ref_fa,
        "wasp_json": out_dir / "orig_wasp_data_files.json",
        "remapped_bam": remapped_bam,
        "locus_id": locus_id,
        "alt_name": alt_name,
        "alt_len": len(alt_contig_seq),
    }


def _read_indel_tsv(out_bam: Path) -> dict[tuple[str, str], dict[str, str]]:
    tsv = out_bam.parent / f"{out_bam.stem}.indel_fragments.tsv"
    with tsv.open("r", encoding="utf-8") as fh:
        return {(r["qname"], r["locus_id"]): r for r in csv.DictReader(fh, delimiter="\t")}


def test_e2e_true_alt_equivalence_recovers_valid_read_via_autodiscovery_and_cli(
    tmp_path: Path,
) -> None:
    """True chr21_KI270873v1_alt-style ungapped full-flank match is exempted and recovers REF+ALT."""
    sc = _build_alt_indel_scenario(tmp_path / "run")
    ref_fa = Path(sc["ref_fa"])
    wasp_json = Path(sc["wasp_json"])
    remapped_bam = Path(sc["remapped_bam"])
    locus_id = str(sc["locus_id"])

    # 1. Baseline WITHOUT .alt file: ALT decoy blocks BOTH fragments!
    out_no_alt = tmp_path / "out_no_alt" / "filt.bam"
    audit_no_alt = run_combinatorics_filter_remapped(
        remapped_bam=str(remapped_bam),
        wasp_data_json=str(wasp_json),
        wasp_out_bam=str(out_no_alt),
    )
    assert "alt_contig_projection" not in audit_no_alt
    rows_no_alt = _read_indel_tsv(out_no_alt)
    assert rows_no_alt[("frag_ref", locus_id)]["accepted_1b"] == "false"
    assert rows_no_alt[("frag_alt", locus_id)]["accepted_1b"] == "false"
    assert "chr21_KI270873v1_alt:" in rows_no_alt[("frag_ref", locus_id)]["decoy_loci"]

    # 2. Explicit --alt-file CLI flag (file NOT at <ref>.alt):
    custom_alt = tmp_path / "explicit_grch38.alt"
    custom_alt.write_text(
        "@HD\tVN:1.6\nchr21_KI270873v1_alt\t0\tchr21\t501\t255\t3000M1D200M\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    out_cli = tmp_path / "out_cli" / "filt.bam"
    res_cli = runner.invoke(
        map_app,
        [
            "filter-remapped",
            str(remapped_bam),
            "--wasp-data-json",
            str(wasp_json),
            "--alt-file",
            str(custom_alt),
            "-o",
            str(out_cli),
        ],
    )
    assert res_cli.exit_code == 0, (res_cli.output, res_cli.exception)
    rows_cli = _read_indel_tsv(out_cli)
    assert rows_cli[("frag_ref", locus_id)]["accepted_1b"] == "true"
    assert rows_cli[("frag_ref", locus_id)]["call"] == "REF"
    assert rows_cli[("frag_ref", locus_id)]["decoy_loci"] == ""
    assert rows_cli[("frag_alt", locus_id)]["accepted_1b"] == "true"
    assert rows_cli[("frag_alt", locus_id)]["call"] == "ALT"
    assert rows_cli[("frag_alt", locus_id)]["decoy_loci"] == ""

    # Confirm recovered WI/WA BAM tags are written onto the filtered BAM:
    with pysam.AlignmentFile(str(out_cli), "rb") as bf:
        calls_by_qn = {
            r.query_name: (r.get_tag("WI"), r.get_tag("WA"))
            for r in bf.fetch(until_eof=True)
            if r.has_tag("WI") and r.has_tag("WA")
        }
    assert calls_by_qn == {
        "frag_ref": (locus_id, "REF"),
        "frag_alt": (locus_id, "ALT"),
    }

    # 3. Auto-discovery when <reference>.alt exists next to ref.fa:
    auto_alt = Path(f"{ref_fa}.alt")
    auto_alt.write_text(custom_alt.read_text(encoding="ascii"), encoding="ascii")
    out_auto = tmp_path / "out_auto" / "filt.bam"
    audit_auto = run_combinatorics_filter_remapped(
        remapped_bam=str(remapped_bam),
        wasp_data_json=str(wasp_json),
        wasp_out_bam=str(out_auto),
    )
    assert audit_auto["alt_contig_projection"]["fragments_all_loci_exempted"] == 2
    rows_auto = _read_indel_tsv(out_auto)
    assert rows_auto[("frag_ref", locus_id)]["accepted_1b"] == "true"
    assert rows_auto[("frag_alt", locus_id)]["accepted_1b"] == "true"


@pytest.mark.parametrize(
    "bad_case,alt_sam_body,expected_reason",
    [
        (
            "gapped_insertion",
            "chr21_KI270873v1_alt\t0\tchr21\t501\t255\t1000M1I2199M\t*\t0\t0\t*\t*\n",
            "gapped_or_unprojected",
        ),
        (
            "gapped_deletion",
            "chr21_KI270873v1_alt\t0\tchr21\t501\t255\t1000M1D2200M\t*\t0\t0\t*\t*\n",
            "gapped_or_unprojected",
        ),
        (
            "multihit_duplicate",
            (
                "chr21_KI270873v1_alt\t0\tchr21\t501\t255\t3000M1D200M\t*\t0\t0\t*\t*\n"
                "chr21_KI270873v1_alt\t0\tchr21\t601\t255\t3000M1D200M\t*\t0\t0\t*\t*\n"
            ),
            "ambiguous_or_multihit_alt",
        ),
        (
            "supplementary_hit",
            (
                "chr21_KI270873v1_alt\t0\tchr21\t501\t255\t3000M1D200M\t*\t0\t0\t*\t*\n"
                "chr21_KI270873v1_alt\t2048\tchr21\t501\t255\t1000S2200M\t*\t0\t0\t*\t*\n"
            ),
            "ambiguous_or_multihit_alt",
        ),
        (
            "wrong_strand",
            "chr21_KI270873v1_alt\t16\tchr21\t1\t255\t3200M\t*\t0\t0\t*\t*\n",
            "sequence_mismatch",
        ),
        (
            "wrong_coordinate",
            "chr21_KI270873v1_alt\t0\tchr21\t521\t255\t3000M1D200M\t*\t0\t0\t*\t*\n",
            "sequence_mismatch",
        ),
        (
            "corrupt_alt_sam",
            "CORRUPT_LINE_ONLY_ONE_COL\n",
            "corrupt_alt_file",
        ),
    ],
)
def test_e2e_invalid_alt_projections_fail_closed(
    tmp_path: Path,
    bad_case: str,
    alt_sam_body: str,
    expected_reason: str,
) -> None:
    """Gapped, multi-hit, wrong-strand, wrong-coordinate, and corrupt .alt files all fail closed."""
    sc = _build_alt_indel_scenario(tmp_path / bad_case)
    alt_path = tmp_path / f"{bad_case}.alt"
    alt_path.write_text("@HD\tVN:1.6\n" + alt_sam_body, encoding="ascii")

    out_bam = tmp_path / f"out_{bad_case}" / "filt.bam"
    audit = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(sc["wasp_json"]),
        wasp_out_bam=str(out_bam),
        alt_file=str(alt_path),
    )
    locus_id = str(sc["locus_id"])
    rows = _read_indel_tsv(out_bam)
    assert rows[("frag_ref", locus_id)]["accepted_1b"] == "false"
    assert rows[("frag_alt", locus_id)]["accepted_1b"] == "false"
    assert audit["alt_contig_projection"]["fragments_all_loci_exempted"] == 0
    assert audit["alt_contig_projection"]["rejection_reasons"].get(expected_reason, 0) >= 2


def test_e2e_partial_flank_below_25bp_rejected(tmp_path: Path) -> None:
    """An ALT contig whose ungapped block ends < 25 bp past the focal indel is REJECTED."""
    chr21 = _make_seq(4000, seed=701)
    # Focal indel is at pos0=1500..1502; alt_offset0=500 -> alt offset 1000..1002.
    # Place a 1D gap only 15 bp past the focal indel (at alt offset 1017 < 1027) so
    # the decoy window cannot project ungapped with ±25 bp flanks, AND also test a
    # truncated ALT contig ending only 15 bp after focal_pos0 + 2:
    truncated_alt = chr21[500:1517]  # ends at chr21:1517 (only 15 bp right flank!)
    sc = _build_alt_indel_scenario(
        tmp_path / "partial_flank",
        alt_contig_seq=truncated_alt,
    )
    alt_path = tmp_path / "partial_flank.alt"
    alt_path.write_text(
        f"@HD\tVN:1.6\nchr21_KI270873v1_alt\t0\tchr21\t501\t255\t{len(truncated_alt)}M\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    out_bam = tmp_path / "out_partial" / "filt.bam"
    audit = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(sc["wasp_json"]),
        wasp_out_bam=str(out_bam),
        alt_file=str(alt_path),
    )
    assert audit["alt_contig_projection"]["fragments_all_loci_exempted"] == 0
    assert audit["alt_contig_projection"]["rejection_reasons"].get("insufficient_flank", 0) >= 2


def test_e2e_mixed_alt_and_non_alt_primary_paralog_rejected(tmp_path: Path) -> None:
    """Mixed ALT + non-ALT primary paralog competitor (chr21_KI270873v1_alt + chr5) is REJECTED."""
    sc = _build_alt_indel_scenario(
        tmp_path / "mixed",
        orig_xa_mode="mixed_alt_and_chr5",
        remap_xa_mode="mixed_alt_and_chr5",
    )
    alt_path = tmp_path / "valid.alt"
    alt_path.write_text(
        "@HD\tVN:1.6\nchr21_KI270873v1_alt\t0\tchr21\t501\t255\t3000M1D200M\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    out_bam = tmp_path / "out_mixed" / "filt.bam"
    audit = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(sc["wasp_json"]),
        wasp_out_bam=str(out_bam),
        alt_file=str(alt_path),
    )
    locus_id = str(sc["locus_id"])
    rows = _read_indel_tsv(out_bam)
    assert rows[("frag_ref", locus_id)]["accepted_1b"] == "false"
    assert rows[("frag_alt", locus_id)]["accepted_1b"] == "false"
    assert audit["alt_contig_projection"]["fragments_all_loci_exempted"] == 0
    assert audit["alt_contig_projection"]["rejection_reasons"].get("non_alt_contig", 0) >= 2


def test_e2e_repeat_completion_competitors_never_dropped(tmp_path: Path) -> None:
    """Repeat-completion competitors have no `.alt` provenance and are NEVER dropped."""
    # Scenario:
    # - Original BAM carries ONLY a valid ALT-contig XA (`chr21_KI270873v1_alt`), which
    #   passes strict `.alt` projection verification.
    # - Remapped BAM has `MAPQ == 0` with NO `XA` tag (unenumerated multimapper), triggering
    #   repeat-completion (`certify_repeat_incomplete_batch_py`).
    # - The reference FASTA contains a genuine non-ALT primary paralog on `chr5` (copying
    #   `chr21[1000:2000]`), so repeat-completion discovers `chr5` as an extra competitor!
    # - Even with a valid `<ref>.alt` present, the repeat-completion competitor MUST NOT
    #   be dropped, so both fragments MUST still fail closed for decoy competition!
    sc = _build_alt_indel_scenario(
        tmp_path / "repeat_guard",
        orig_xa_mode="alt_only",
        remap_xa_mode="none",
        remap_mapq0_no_xa=True,
    )
    alt_path = tmp_path / "valid_repeat.alt"
    alt_path.write_text(
        "@HD\tVN:1.6\nchr21_KI270873v1_alt\t0\tchr21\t501\t255\t3000M1D200M\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    out_bam = tmp_path / "out_repeat" / "filt.bam"
    audit = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(sc["wasp_json"]),
        wasp_out_bam=str(out_bam),
        alt_file=str(alt_path),
        v7a_repeat_completion=True,
    )
    locus_id = str(sc["locus_id"])
    rows = _read_indel_tsv(out_bam)
    # V7a ran and certified the unenumerated fragments by adding the genuine chr5 paralog:
    assert audit["v7a_repeat_completion_stats"] is not None
    assert audit["v7a_repeat_completion_stats"]["certified_count"] == 2
    assert audit["v7a_repeat_completion_stats"]["total_extra_decoy_windows"] >= 2
    # The valid ALT BAM decoy was verified, YET the repeat-completion competitor was NEVER dropped,
    # so neither fragment is falsely accepted:
    assert audit["alt_contig_projection"]["fragments_all_loci_exempted"] == 2
    assert rows[("frag_ref", locus_id)]["accepted_1b"] == "false"
    assert rows[("frag_alt", locus_id)]["accepted_1b"] == "false"
    assert "decoy" in rows[("frag_ref", locus_id)]["reason"]
    assert "decoy" in rows[("frag_alt", locus_id)]["reason"]


def test_e2e_absent_alt_file_byte_identical_noop(tmp_path: Path) -> None:
    """Absent .alt file degrades cleanly as a byte-identical no-op across all emitted artifacts."""
    sc = _build_alt_indel_scenario(tmp_path / "noop")
    ref_fa = Path(sc["ref_fa"])
    assert not Path(f"{ref_fa}.alt").exists()

    out_a = tmp_path / "run_a" / "filt.bam"
    out_b = tmp_path / "run_b" / "filt.bam"
    audit_a = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(sc["wasp_json"]),
        wasp_out_bam=str(out_a),
    )
    audit_b = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(sc["wasp_json"]),
        wasp_out_bam=str(out_b),
        alt_file=None,
    )
    assert "alt_contig_projection" not in audit_a
    assert "alt_contig_projection" not in audit_b

    for suffix in (".indel_fragments.tsv", ".indel_fragments_trace.jsonl"):
        p_a = out_a.parent / f"{out_a.stem}{suffix}"
        p_b = out_b.parent / f"{out_b.stem}{suffix}"
        assert p_a.read_bytes() == p_b.read_bytes()

    # Audit JSONs identical aside from output directory path strings:
    norm_a = json.loads((out_a.parent / f"{out_a.stem}.indel_filter_audit.json").read_text())
    norm_b = json.loads((out_b.parent / f"{out_b.stem}.indel_filter_audit.json").read_text())
    for k in ("wasp_out_bam", "indel_fragments_tsv", "indel_fragments_trace_jsonl"):
        norm_a.pop(k, None)
        norm_b.pop(k, None)
    assert norm_a == norm_b


def test_e2e_explicit_missing_alt_file_cli_fails_closed(tmp_path: Path) -> None:
    """Passing a nonexistent --alt-file on CLI exits cleanly with BadParameter (exit code 2)."""
    sc = _build_alt_indel_scenario(tmp_path / "missing_cli")
    out_bam = tmp_path / "out_missing" / "filt.bam"
    res = runner.invoke(
        map_app,
        [
            "filter-remapped",
            str(sc["remapped_bam"]),
            "--wasp-data-json",
            str(sc["wasp_json"]),
            "--alt-file",
            str(tmp_path / "does_not_exist.alt"),
            "-o",
            str(out_bam),
        ],
    )
    assert res.exit_code == 2
    assert not out_bam.exists()


def test_e2e_multi_locus_joint_cluster_partial_exemption_protects_uncovered_locus(
    tmp_path: Path,
) -> None:
    """In a multi-locus joint cluster, an ALT window covering only one focal locus never drops decoys for an uncovered distant focal SNV."""
    work_dir = tmp_path / "joint_partial"
    work_dir.mkdir(parents=True, exist_ok=True)
    chr21 = _make_seq(5500, seed=811)
    # Focal indel at pos0=1500 (`chr21:1501`), distant co-clustered focal SNV at pos0=2250 (`chr21:2251`).
    # Cluster window spans ~[450, 2550], so BOTH loci belong to the same cluster in joint mode.
    indel_pos0 = 1500
    indel_ref = chr21[indel_pos0 : indel_pos0 + 2]
    indel_alt = chr21[indel_pos0]
    indel_lid = f"chr21:{indel_pos0 + 1}:{indel_ref}:{indel_alt}"

    snv_pos0 = 2250
    snv_ref = chr21[snv_pos0]
    snv_alt = "G" if snv_ref != "G" else "A"
    snv_lid = f"chr21:{snv_pos0 + 1}:{snv_ref}:{snv_alt}"

    # ALT contig covers chr21[500:2200] (length 1700): covers indel_pos0=1500 with huge flanks,
    # does NOT cover snv_pos0=2250!
    alt_name = "chr21_KI270873v1_alt"
    alt_offset0 = 500
    alt_seq = chr21[alt_offset0:2200]
    contigs = {"chr21": chr21, alt_name: alt_seq}
    ref_fa = work_dir / "ref.fa"
    _write_indexed_fasta(ref_fa, contigs)

    vcf_path = work_dir / "donor.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        f"##contig=<ID=chr21,length={len(chr21)}>\n"
        f"##contig=<ID={alt_name},length={len(alt_seq)}>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDONOR1\n"
        f"chr21\t{indel_pos0 + 1}\t.\t{indel_ref}\t{indel_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n"
        f"chr21\t{snv_pos0 + 1}\t.\t{snv_ref}\t{snv_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n",
        encoding="utf-8",
    )

    r1_pos0 = 1460
    r2_pos0 = 1640
    ref_r1 = chr21[r1_pos0 : r1_pos0 + 100]
    ref_r2 = rc_seq(chr21[r2_pos0 : r2_pos0 + 100])
    fq1 = work_dir / "r1.fq"
    fq2 = work_dir / "r2.fq"
    _write_fastq_pairs(fq1, fq2, [("frag_joint", ref_r1, ref_r2)])

    xa1 = f"{alt_name},+{r1_pos0 - alt_offset0 + 1},100M,0;"
    xa2 = f"{alt_name},-{r2_pos0 - alt_offset0 + 1},100M,0;"
    orig_bam = work_dir / "orig.bam"
    _write_paired_bam(
        orig_bam,
        contigs,
        [
            {
                "qname": "frag_joint",
                "seq": ref_r1,
                "qual": "I" * 100,
                "flag": 0x1 | 0x2 | 0x20 | 0x40,
                "chrom": "chr21",
                "pos0": r1_pos0,
                "mapq": 0,
                "cigar": "100M",
                "mate_pos0": r2_pos0,
                "tlen": 280,
                "tags": {"AS": 100, "XS": 100, "XA": xa1},
            },
            {
                "qname": "frag_joint",
                "seq": rc_seq(ref_r2),
                "qual": "I" * 100,
                "flag": 0x1 | 0x2 | 0x10 | 0x80,
                "chrom": "chr21",
                "pos0": r2_pos0,
                "mapq": 0,
                "cigar": "100M",
                "mate_pos0": r1_pos0,
                "tlen": -280,
                "tags": {"AS": 100, "XS": 100, "XA": xa2},
            },
        ],
    )

    out_dir = work_dir / "remap_out"
    bundle = run_combinatorics_make_reads(
        bam_file=str(orig_bam),
        variant_file=str(vcf_path),
        reference=str(ref_fa),
        variants_mode="joint",
        samples=["DONOR1"],
        out_dir=str(out_dir),
        fastq_r1=str(fq1),
        fastq_r2=str(fq2),
    )
    recs1 = _read_fq(Path(bundle["remap_fq1"]))
    recs2 = _read_fq(Path(bundle["remap_fq2"]))
    remap_recs: list[dict] = []
    for (qn1, s1, q1), (qn2, s2, q2) in zip(recs1, recs2):
        remap_recs.append(
            {
                "qname": qn1,
                "seq": s1,
                "qual": q1,
                "flag": 0x1 | 0x2 | 0x20 | 0x40,
                "chrom": "chr21",
                "pos0": r1_pos0,
                "mapq": 0,
                "cigar": f"{len(s1)}M",
                "mate_pos0": r2_pos0,
                "tlen": 280,
                "tags": {"AS": 100, "XS": 100, "XA": xa1},
            }
        )
        remap_recs.append(
            {
                "qname": qn2,
                "seq": rc_seq(s2),
                "qual": q2[::-1],
                "flag": 0x1 | 0x2 | 0x10 | 0x80,
                "chrom": "chr21",
                "pos0": r2_pos0,
                "mapq": 0,
                "cigar": f"{len(s2)}M",
                "mate_pos0": r1_pos0,
                "tlen": -280,
                "tags": {"AS": 100, "XS": 100, "XA": xa2},
            }
        )
    remapped_bam = work_dir / "remapped.bam"
    _write_paired_bam(remapped_bam, contigs, remap_recs)

    alt_path = Path(f"{ref_fa}.alt")
    alt_path.write_text(
        f"@HD\tVN:1.6\n{alt_name}\t0\tchr21\t501\t255\t{len(alt_seq)}M\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    out_bam = work_dir / "out" / "filt.bam"
    audit = run_combinatorics_filter_remapped(
        remapped_bam=str(remapped_bam),
        wasp_data_json=str(out_dir / "orig_wasp_data_files.json"),
        wasp_out_bam=str(out_bam),
    )
    rows = _read_indel_tsv(out_bam)
    # Focal indel was verified & recovered:
    assert audit["alt_contig_projection"]["fragments_partial_loci_exempted"] == 1
    assert rows[("frag_joint", indel_lid)]["accepted_1b"] == "true"
    assert rows[("frag_joint", indel_lid)]["call"] == "REF"
    assert rows[("frag_joint", indel_lid)]["decoy_loci"] == ""
    # Distant focal SNV was NOT covered by the ALT projection, so its decoy_loci were preserved:
    assert rows[("frag_joint", snv_lid)]["accepted_1b"] == "false"
    assert f"{alt_name}:" in rows[("frag_joint", snv_lid)]["decoy_loci"]


# ---------------------------------------------------------------------------
# DEF-03b: Symlinked --reference .alt auto-discovery & DEF-04: explicit --alt-file on SNV
# ---------------------------------------------------------------------------


def test_discover_alt_file_symlink_layouts(tmp_path: Path) -> None:
    import os

    target_dir = tmp_path / "target"
    link_dir = tmp_path / "link_dir"
    target_dir.mkdir()
    link_dir.mkdir()

    real_fa = target_dir / "genome.fa"
    real_fa.write_text(">chr1\nACGT\n", encoding="ascii")
    link_fa = link_dir / "genome.fa"
    link_fa.symlink_to(real_fa)

    # Neither sibling exists -> None
    assert discover_alt_file(link_fa, None) is None

    # Target-sibling exists -> returns resolved path (even when target_dir is accessed via symlink)
    target_alt = target_dir / "genome.fa.alt"
    target_alt.write_text("@SQ\tSN:chr1\tLN:4\n", encoding="ascii")
    target_dir_alias = tmp_path / "target_alias"
    target_dir_alias.symlink_to(target_dir)
    assert discover_alt_file(target_dir_alias / "genome.fa", None) == target_alt.resolve()
    assert discover_alt_file(link_fa, None) == target_alt.resolve()

    # Symlink-sibling takes precedence over target-sibling
    link_alt = link_dir / "genome.fa.alt"
    link_alt.write_text("@SQ\tSN:chr1\tLN:4\n", encoding="ascii")
    assert discover_alt_file(link_fa, None) == link_alt.resolve()

    # Unreadable explicit --alt-file raises PermissionError / OSError (when not running as root)
    if os.geteuid() != 0:
        unreadable = tmp_path / "unreadable.alt"
        unreadable.write_text("@SQ\tSN:chr1\tLN:4\n", encoding="ascii")
        unreadable.chmod(0o000)
        try:
            with pytest.raises(OSError):
                discover_alt_file(real_fa, unreadable)
        finally:
            unreadable.chmod(0o644)


def test_e2e_symlinked_reference_autodiscovers_sibling_alt_file(
    tmp_path: Path, monkeypatch
) -> None:
    """DEF-03b: symlinked --reference with sibling .alt (and NO sibling .fai) auto-discovers across CWDs."""
    sc = _build_alt_indel_scenario(tmp_path / "base")
    real_fa = Path(sc["ref_fa"])
    assert Path(f"{real_fa}.fai").is_file()
    assert not Path(f"{real_fa}.alt").exists()

    # Create symlinked reference directory containing ONLY genome.fa symlink + genome.fa.alt (no .fai!)
    link_dir = tmp_path / "hpc_ref"
    link_dir.mkdir()
    link_fa = link_dir / "genome.fa"
    link_fa.symlink_to(real_fa)
    link_alt = link_dir / "genome.fa.alt"
    link_alt.write_text(
        f"@HD\tVN:1.6\n{sc['alt_name']}\t0\tchr21\t501\t255\t{sc['alt_len']}M\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    assert not Path(f"{link_fa}.fai").exists()

    # Run Step 1 using a relative path to the symlink from tmp_path
    monkeypatch.chdir(tmp_path)
    out_dir = tmp_path / "symlink_step1"
    bundle = run_combinatorics_make_reads(
        bam_file=str(tmp_path / "base" / "orig.bam"),
        variant_file=str(tmp_path / "base" / "donor.vcf"),
        reference="hpc_ref/genome.fa",
        variants_mode="indel",
        samples=["DONOR1"],
        out_dir=str(out_dir),
        fastq_r1=str(tmp_path / "base" / "orig_r1.fq"),
        fastq_r2=str(tmp_path / "base" / "orig_r2.fq"),
        indel_constructor="twin5p",
        indel_background_policy="marginalized",
    )
    # reference_file stays resolved (for .fai / Rust), while reference_input_file preserves absolute symlink
    assert Path(bundle["reference_file"]) == real_fa.resolve()
    assert Path(bundle["reference_input_file"]) == link_fa.absolute()

    # Run Step 2 from a completely different CWD without passing --alt-file
    other_cwd = tmp_path / "step2_cwd"
    other_cwd.mkdir()
    monkeypatch.chdir(other_cwd)
    out_bam = other_cwd / "filt.bam"
    audit = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(out_dir / "orig_wasp_data_files.json"),
        wasp_out_bam=str(out_bam),
    )
    assert "alt_contig_projection" in audit
    assert Path(audit["alt_contig_projection"]["alt_file"]) == link_alt.resolve()
    assert audit["alt_contig_projection"]["fragments_all_loci_exempted"] == 2
    rows = _read_indel_tsv(out_bam)
    assert rows[("frag_ref", sc["locus_id"])]["accepted_1b"] == "true"
    assert rows[("frag_alt", sc["locus_id"])]["accepted_1b"] == "true"


def test_e2e_legacy_bundle_without_reference_input_file_and_repointed_symlink(
    tmp_path: Path,
) -> None:
    """DEF-03b: legacy bundles without reference_input_file and re-pointed symlinks fail safely."""
    sc = _build_alt_indel_scenario(tmp_path / "base")
    orig_json = Path(sc["wasp_json"])
    bundle_data = json.loads(orig_json.read_text(encoding="utf-8"))

    # 1. Legacy bundle (no reference_input_file) falls back cleanly to reference_file
    legacy_bundle = dict(bundle_data)
    legacy_bundle.pop("reference_input_file", None)
    legacy_json = tmp_path / "legacy_wasp_data_files.json"
    legacy_json.write_text(json.dumps(legacy_bundle), encoding="utf-8")
    out_legacy = tmp_path / "out_legacy" / "filt.bam"
    audit_legacy = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(legacy_json),
        wasp_out_bam=str(out_legacy),
    )
    assert "alt_contig_projection" not in audit_legacy

    # 2. Re-pointed symlink: reference_input_file now points to a DIFFERENT FASTA -> ignore its sibling .alt!
    other_fa = tmp_path / "other_genome.fa"
    other_fa.write_text(">chr1\nACGT\n", encoding="ascii")
    repoint_dir = tmp_path / "repointed"
    repoint_dir.mkdir()
    repoint_link = repoint_dir / "genome.fa"
    repoint_link.symlink_to(other_fa)
    bogus_alt = repoint_dir / "genome.fa.alt"
    bogus_alt.write_text(
        f"@HD\tVN:1.6\n{sc['alt_name']}\t0\tchr21\t501\t255\t{sc['alt_len']}M\t*\t0\t0\t*\t*\n",
        encoding="ascii",
    )
    repoint_bundle = dict(bundle_data)
    repoint_bundle["reference_input_file"] = str(repoint_link)
    repoint_json = tmp_path / "repoint_wasp_data_files.json"
    repoint_json.write_text(json.dumps(repoint_bundle), encoding="utf-8")
    out_repoint = tmp_path / "out_repoint" / "filt.bam"
    audit_repoint = run_combinatorics_filter_remapped(
        remapped_bam=str(sc["remapped_bam"]),
        wasp_data_json=str(repoint_json),
        wasp_out_bam=str(out_repoint),
    )
    assert "alt_contig_projection" not in audit_repoint


@pytest.mark.parametrize("input_mode", ["snv_json", "snv_positional"])
@pytest.mark.parametrize("alt_exists", [False, True])
def test_cli_alt_file_rejected_on_snv_bundle_and_positional_bams(
    tmp_path: Path, input_mode: str, alt_exists: bool
) -> None:
    """DEF-04: explicit --alt-file on SNV JSON bundles or positional SNV BAMs must fail closed (rc=2)."""
    contigs = {"chr1": "A" * 200}
    bam = tmp_path / "sample.bam"
    _write_paired_bam(bam, contigs, [])
    alt_path = tmp_path / "test.alt"
    if alt_exists:
        alt_path.write_text("@HD\tVN:1.6\n", encoding="ascii")
    out_bam = tmp_path / "out_filt.bam"

    args = ["filter-remapped", str(bam)]
    if input_mode == "snv_json":
        snv_json = tmp_path / "snv_wasp_data_files.json"
        snv_json.write_text(
            json.dumps(
                {
                    "to_remap_bam": str(bam),
                    "keep_bam": str(bam),
                    "out_dir": str(tmp_path),
                    "bam_prefix": "sample",
                    "is_paired": False,
                }
            ),
            encoding="utf-8",
        )
        args.extend(["--wasp-data-json", str(snv_json)])
    else:
        args.extend([str(bam), str(bam)])
    args.extend(["--alt-file", str(alt_path), "-o", str(out_bam)])

    res = runner.invoke(map_app, args, env={"NO_COLOR": "1", "TERM": "dumb"})
    assert res.exit_code == 2, (res.output, res.exception)
    clean_output = re.sub(r"\x1b\[[0-9;]*m", "", res.output)
    assert "--alt-file" in clean_output
    assert not out_bam.exists()


def test_cli_missing_wasp_data_json_and_unreadable_alt_file_fail_closed(tmp_path: Path) -> None:
    """DEF-04 & DEF-03b: missing --wasp-data-json and unreadable explicit --alt-file exit rc=2."""
    import os

    sc = _build_alt_indel_scenario(tmp_path / "cli_guards")
    out_missing_json = tmp_path / "missing_json.bam"
    res_json = runner.invoke(
        map_app,
        [
            "filter-remapped",
            str(sc["remapped_bam"]),
            "--wasp-data-json",
            str(tmp_path / "nonexistent.json"),
            "-o",
            str(out_missing_json),
        ],
    )
    assert res_json.exit_code == 2, (res_json.output, res_json.exception)
    assert not out_missing_json.exists()

    if os.geteuid() != 0:
        unreadable = tmp_path / "unreadable.alt"
        unreadable.write_text("@HD\tVN:1.6\n", encoding="ascii")
        unreadable.chmod(0o000)
        out_unreadable = tmp_path / "unreadable.bam"
        try:
            res_unreadable = runner.invoke(
                map_app,
                [
                    "filter-remapped",
                    str(sc["remapped_bam"]),
                    "--wasp-data-json",
                    str(sc["wasp_json"]),
                    "--alt-file",
                    str(unreadable),
                    "-o",
                    str(out_unreadable),
                ],
            )
            assert res_unreadable.exit_code == 2, (res_unreadable.output, res_unreadable.exception)
            assert not out_unreadable.exists()
        finally:
            unreadable.chmod(0o644)
