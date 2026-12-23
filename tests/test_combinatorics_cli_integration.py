"""End-to-end integration tests for first-class WASP2 `--variants {snv, indel, joint}` CLI."""

from __future__ import annotations

import json
from pathlib import Path

import polars as pl
import pysam
import pytest
from typer.testing import CliRunner

from analysis.run_analysis import run_ai_analysis
from counting.__main__ import app as count_app
from mapping.__main__ import app as map_app
from wasp2.combinatorics_indels import rc_seq

runner = CliRunner()


def _make_deterministic_seq(length: int, seed: int) -> str:
    x = seed ^ 0x9E3779B97F4A7C15
    bases = "ACGT"
    out = []
    for _ in range(length):
        x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
        x ^= (x >> 7) & 0xFFFFFFFFFFFFFFFF
        x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
        out.append(bases[x & 3])
    return "".join(out)


def _write_indexed_fasta(fasta_path: Path, contigs: dict[str, str]) -> None:
    with fasta_path.open("w", encoding="ascii") as wf:
        for name, seq in contigs.items():
            wf.write(f">{name}\n{seq}\n")
    pysam.faidx(str(fasta_path))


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


def _simulate_linear_aligner_on_fastq(
    fq1: Path,
    fq2: Path,
    contigs: dict[str, str],
    out_bam: Path,
    paralog_subseq: str | None = None,
) -> None:
    """Deterministic local aligner for unit tests (places queries on `chr1` or `chr2_decoy` paralog)."""
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": k, "LN": len(v)} for k, v in contigs.items()],
        }
    )
    unsorted_bam = out_bam.with_suffix(".unsorted.bam")

    def _read_fq(p: Path) -> list[tuple[str, str, str]]:
        lines = p.read_text(encoding="ascii").splitlines()
        out = []
        for i in range(0, len(lines), 4):
            qn = lines[i][1:].split()[0]
            if qn.endswith(("/1", "/2")):
                qn = qn[:-2]
            out.append((qn, lines[i + 1], lines[i + 3]))
        return out

    recs1 = _read_fq(fq1)
    recs2 = _read_fq(fq2)
    chr1_seq = contigs["chr1"]

    def _place_on_chr1(seq: str, is_rev: bool) -> tuple[str, int, str]:
        target_seq = rc_seq(seq) if is_rev else seq
        L = len(target_seq)
        # Check exact match on chr2_decoy first if planted paralog matches:
        if paralog_subseq and (paralog_subseq in target_seq) and "chr2_decoy" in contigs:
            idx2 = contigs["chr2_decoy"].find(target_seq[:30])
            if idx2 >= 0:
                return "chr2_decoy", idx2, f"{L}M"
        # Exact full match on chr1:
        idx = chr1_seq.find(target_seq)
        if idx >= 0:
            return "chr1", idx, f"{L}M"
        # 1-2 SNP mismatch Ungapped match on chr1 (mirrors BWA/Bowtie2 on SNV reads):
        seed_l = target_seq[:22]
        idx_l = chr1_seq.find(seed_l)
        if idx_l >= 0 and idx_l + L <= len(chr1_seq):
            mm = sum(1 for a, b in zip(target_seq, chr1_seq[idx_l : idx_l + L]) if a != b)
            if mm <= 2:
                return "chr1", idx_l, f"{L}M"
        seed_r = target_seq[-22:]
        idx_r = chr1_seq.find(seed_r)
        if idx_r >= 0 and idx_r + 22 - L >= 0:
            st0 = idx_r + 22 - L
            mm = sum(1 for a, b in zip(target_seq, chr1_seq[st0 : st0 + L]) if a != b)
            if mm <= 2:
                return "chr1", st0, f"{L}M"
        # Indel-spanning soft-clipped alignment on linear reference:
        if idx_l >= 0:
            clip_r = L - 22
            return "chr1", idx_l, f"22M{clip_r}S"
        if idx_r >= 0:
            clip_l = L - 22
            return "chr1", idx_r, f"{clip_l}S22M"
        return "chr1", 100, f"{L}M"

    with pysam.AlignmentFile(str(unsorted_bam), "wb", header=header) as wb:
        for (qn1, s1, q1), (qn2, s2, q2) in zip(recs1, recs2):
            assert qn1 == qn2
            ch1, p1, cig1 = _place_on_chr1(s1, is_rev=False)
            ch2, p2, cig2 = _place_on_chr1(s2, is_rev=True)

            a1 = pysam.AlignedSegment(header)
            a1.query_name = qn1
            a1.query_sequence = s1
            a1.flag = 0x1 | 0x2 | 0x20 | 0x40
            a1.reference_id = header.get_tid(ch1)
            a1.reference_start = p1
            a1.mapping_quality = 60
            a1.cigarstring = cig1
            a1.query_qualities = pysam.qualitystring_to_array(q1)
            a1.next_reference_id = header.get_tid(ch2)
            a1.next_reference_start = p2
            a1.template_length = (p2 + len(s2)) - p1 if ch1 == ch2 else 0

            a2 = pysam.AlignedSegment(header)
            a2.query_name = qn2
            a2.query_sequence = rc_seq(s2)
            a2.flag = 0x1 | 0x2 | 0x10 | 0x80
            a2.reference_id = header.get_tid(ch2)
            a2.reference_start = p2
            a2.mapping_quality = 60
            a2.cigarstring = cig2
            a2.query_qualities = pysam.qualitystring_to_array(q2[::-1])
            a2.next_reference_id = header.get_tid(ch1)
            a2.next_reference_start = p1
            a2.template_length = -a1.template_length

            # If a decoy paralog exists on chr2_decoy, also attach XA tag when matching paralog_subseq:
            if paralog_subseq and (paralog_subseq in s1 or paralog_subseq in rc_seq(s2)):
                a1.set_tag("XA", "chr2_decoy,+200,100M,0;", value_type="Z")

            wb.write(a1)
            wb.write(a2)

    pysam.sort("-o", str(out_bam), str(unsorted_bam))
    unsorted_bam.unlink(missing_ok=True)
    pysam.index(str(out_bam))


@pytest.mark.parametrize("constructor", ["twin5p", "shared-footprint"])
@pytest.mark.parametrize("bg_policy", ["marginalized", "robust-agreement"])
def test_joint_and_indel_cli_end_to_end(tmp_path: Path, constructor: str, bg_policy: str) -> None:
    """Verify `wasp2-map make-reads -> filter-remapped -> wasp2-count -> wasp2-analyze` in joint mode."""
    chr1_ref = _make_deterministic_seq(3200, seed=101)
    chr2_decoy = _make_deterministic_seq(900, seed=202)

    # Plant three variants on chr1:
    # 1) Pure phased SNV at 1-based pos 401 (`pos0 = 400`, GT `0|1`):
    snv_pos0 = 400
    snv_ref = chr1_ref[snv_pos0]
    snv_alt = "T" if snv_ref != "T" else "C"

    # 2) Focal 13 bp insertion at 1-based pos 1501 (`pos0 = 1500`, GT `1|0` so hap0=ALT, hap1=REF!)
    #    PLUS a linked cis SNP 25 bp upstream (`pos0 = 1475`, GT `1|0` in same PS=1):
    ins_pos0 = 1500
    ins_ref = chr1_ref[ins_pos0]
    ins_seq = "GTACGTACGTACG"
    ins_alt = ins_ref + ins_seq

    cis_pos0 = 1475
    cis_ref = chr1_ref[cis_pos0]
    cis_alt = "G" if cis_ref != "G" else "A"

    # Plant an exact copy of a decoy region at `pos0 = 2500` onto `chr2_decoy[200:500]` to test decoy rejection:
    decoy_pos0 = 2500
    decoy_ref = chr1_ref[decoy_pos0]
    decoy_alt = decoy_ref + "ACTGACTG"
    paralog_hap_alt = (
        chr1_ref[decoy_pos0 - 120 : decoy_pos0 + 1]
        + "ACTGACTG"
        + chr1_ref[decoy_pos0 + 1 : decoy_pos0 + 180]
    )
    chr2_decoy = chr2_decoy[:200] + paralog_hap_alt + chr2_decoy[200 + len(paralog_hap_alt) :]

    ref_fa = tmp_path / "ref.fa"
    contigs = {"chr1": chr1_ref, "chr2_decoy": chr2_decoy}
    _write_indexed_fasta(ref_fa, contigs)

    vcf_path = tmp_path / "donor.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "##contig=<ID=chr1,length=3200>\n"
        "##contig=<ID=chr2_decoy,length=900>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDONOR1\n"
        f"chr1\t{snv_pos0 + 1}\t.\t{snv_ref}\t{snv_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n"
        f"chr1\t{cis_pos0 + 1}\t.\t{cis_ref}\t{cis_alt}\t.\tPASS\t.\tGT:PS\t1|0:1\n"
        f"chr1\t{ins_pos0 + 1}\t.\t{ins_ref}\t{ins_alt}\t.\tPASS\t.\tGT:PS\t1|0:1\n"
        f"chr1\t{decoy_pos0 + 1}\t.\t{decoy_ref}\t{decoy_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n",
        encoding="utf-8",
    )

    # Construct true donor haplotypes around `ins_pos0`:
    # hap0 (`1|0` -> carries cis_alt + ins_alt):
    hap0_ins = (
        chr1_ref[1300:cis_pos0]
        + cis_alt
        + chr1_ref[cis_pos0 + 1 : ins_pos0 + 1]
        + ins_seq
        + chr1_ref[ins_pos0 + 1 : 1800]
    )
    # hap1 (`1|0` -> carries cis_ref + ins_ref):
    hap1_ref = chr1_ref[1300:1800]

    fastq_pairs: list[tuple[str, str, str]] = []
    # 1) Non-variant keep pair (`chr1:900..1080`):
    fastq_pairs.append(("keep_pair_1", chr1_ref[900:1000], rc_seq(chr1_ref[980:1080])))

    # 2) Pure SNV pairs at `snv_pos0 = 400` (3 REF, 3 ALT):
    snv_hap_alt = chr1_ref[:snv_pos0] + snv_alt + chr1_ref[snv_pos0 + 1 :]
    for i in range(3):
        st = 360 + i * 3
        fastq_pairs.append(
            (f"snv_ref_{i}", chr1_ref[st : st + 90], rc_seq(chr1_ref[st + 70 : st + 160]))
        )
        fastq_pairs.append(
            (f"snv_alt_{i}", snv_hap_alt[st : st + 90], rc_seq(snv_hap_alt[st + 70 : st + 160]))
        )

    # 3) Indel pairs at `ins_pos0 = 1500` (offset in `hap0_ins`/`hap1_ref`: `ins` is at index `200`):
    #    - 4 enclosing REF pairs (`1A` + `1B`)
    #    - 4 enclosing ALT pairs (`1A` + `1B`)
    #    - 2 insertion-interior ALT pairs (`1B`-only! R1 starts 4 bp inside the 13 bp insertion!)
    for i in range(4):
        off = 155 + i * 4
        fastq_pairs.append(
            (f"ind_ref_enc_{i}", hap1_ref[off : off + 100], rc_seq(hap1_ref[off + 95 : off + 195]))
        )
        fastq_pairs.append(
            (f"ind_alt_enc_{i}", hap0_ins[off : off + 100], rc_seq(hap0_ins[off + 95 : off + 195]))
        )
    for i in range(2):
        # `ins_seq` starts at index `201` in `hap0_ins`: start R1 at `204 + i` (inside insertion!):
        off_int = 204 + i
        fastq_pairs.append(
            (
                f"ind_alt_interior_{i}",
                hap0_ins[off_int : off_int + 100],
                rc_seq(hap0_ins[off_int + 60 : off_int + 160]),
            )
        )

    # 4) Paralog-confounded read at `decoy_pos0 = 2500` (matches `chr2_decoy` paralog -> MUST BE REJECTED!):
    fastq_pairs.append(
        (
            "paralog_decoy_read",
            paralog_hap_alt[70:170],
            rc_seq(paralog_hap_alt[130:230]),
        )
    )

    fq1 = tmp_path / "orig_R1.fq"
    fq2 = tmp_path / "orig_R2.fq"
    _write_fastq_pairs(fq1, fq2, fastq_pairs)

    orig_bam = tmp_path / "sample.bam"
    _simulate_linear_aligner_on_fastq(
        fq1, fq2, contigs, orig_bam, paralog_subseq=paralog_hap_alt[95:145]
    )

    # Step 1: `wasp2-map make-reads --variants joint`
    out_dir = tmp_path / "wasp_out"
    res_make = runner.invoke(
        map_app,
        [
            "make-reads",
            str(orig_bam),
            str(vcf_path),
            "--samples",
            "DONOR1",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--fastq-r1",
            str(fq1),
            "--fastq-r2",
            str(fq2),
            "--indel-constructor",
            constructor,
            "--indel-background-policy",
            bg_policy,
            "-o",
            str(out_dir),
        ],
    )
    assert res_make.exit_code == 0, res_make.output

    bundle_json = out_dir / "sample_wasp_data_files.json"
    bundle = json.loads(bundle_json.read_text(encoding="utf-8"))
    assert bundle["indel_constructor"] == constructor
    assert bundle["indel_background_policy"] == bg_policy

    # Step 2: Align unified swapped FASTQs
    remapped_bam = tmp_path / "remapped.bam"
    _simulate_linear_aligner_on_fastq(
        Path(bundle["remap_fq1"]),
        Path(bundle["remap_fq2"]),
        contigs,
        remapped_bam,
        paralog_subseq=paralog_hap_alt[95:145],
    )

    # Step 3: `wasp2-map filter-remapped`
    filt_bam = out_dir / "sample_wasp_filt.bam"
    res_filt = runner.invoke(
        map_app,
        [
            "filter-remapped",
            str(remapped_bam),
            "--json",
            str(bundle_json),
            "-o",
            str(filt_bam),
        ],
    )
    assert res_filt.exit_code == 0, res_filt.output
    assert filt_bam.is_file()

    # Step 4: `wasp2-count count-variants --variants joint --emit-capture-offset 1.033`
    counts_tsv = out_dir / "counts.tsv"
    res_cnt = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_path),
            "--samples",
            "DONOR1",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--emit-capture-offset",
            "1.033",
            "-o",
            str(counts_tsv),
        ],
    )
    assert res_cnt.exit_code == 0, res_cnt.output

    df_primary = pl.read_csv(counts_tsv, separator="\t")
    assert df_primary.columns == [
        "chrom",
        "pos",
        "ref",
        "alt",
        "GT",
        "ref_count",
        "alt_count",
        "other_count",
    ]

    # Check SNV row (`pos = 401`): 3 REF, 3 ALT
    snv_row = df_primary.filter(pl.col("pos") == snv_pos0 + 1).row(0, named=True)
    assert snv_row["ref_count"] == 3
    assert snv_row["alt_count"] == 3

    # Check Indel row (`pos = 1501`, GT `1|0`!):
    ind_row = df_primary.filter(pl.col("pos") == ins_pos0 + 1).row(0, named=True)
    assert ind_row["ref_count"] == 4
    if constructor == "twin5p":
        # `twin5p` rescues BOTH the 4 enclosing ALT pairs AND the 2 insertion-interior ALT pairs (`6` ALT total)!
        assert ind_row["alt_count"] == 6
    else:
        assert ind_row["alt_count"] >= 4

    # Check Paralog-confounded Indel row (`pos = 2501`): MUST have 0 accepted reads!
    dec_row = df_primary.filter(pl.col("pos") == decoy_pos0 + 1).row(0, named=True)
    assert dec_row["ref_count"] == 0
    assert dec_row["alt_count"] == 0

    # Check nested 1A <= 1B sidecar table + optional offset columns:
    sidecar_tsv = out_dir / "counts.indel_combinatorics_counts.tsv"
    df_side = pl.read_csv(sidecar_tsv, separator="\t")
    ins_side = df_side.filter(pl.col("pos") == ins_pos0 + 1).row(0, named=True)
    assert ins_side["nested_1a_subset_1b"] is True
    assert ins_side["ref_count_1a"] <= ins_side["ref_count_1b"]
    assert ins_side["alt_count_1a"] == 4
    if constructor == "twin5p":
        assert ins_side["alt_count_1b"] == 6
    assert ins_side["eta_capture_offset"] == pytest.approx(1.033)
    assert 0.0 < ins_side["theta_adjusted_1b"] < 1.0

    # Step 5: Verify `counts.tsv` flows directly into `wasp2-analyze` (`run_ai_analysis`) without schema conflicts!
    ai_out = out_dir / "ai_results.tsv"
    run_ai_analysis(
        count_file=counts_tsv,
        min_count=4,
        pseudocount=1,
        phased=True,
        out_file=str(ai_out),
        per_variant=True,
    )
    assert ai_out.is_file()
    ai_df = pl.read_csv(ai_out, separator="\t")
    assert ai_df.height >= 2


def test_bam_unclipped_fallback_accepts_unclipped_and_fails_closed_on_hardclip(
    tmp_path: Path,
) -> None:
    """Verify `--bam-unclipped-fallback` works without FASTQs and rejects hard-clipped templates."""
    chr1_ref = _make_deterministic_seq(1200, seed=303)
    del_pos0 = 500
    del_ref = chr1_ref[del_pos0 : del_pos0 + 6]  # 5 bp deletion
    del_alt = chr1_ref[del_pos0]

    ref_fa = tmp_path / "ref.fa"
    _write_indexed_fasta(ref_fa, {"chr1": chr1_ref})

    vcf_path = tmp_path / "del.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "##contig=<ID=chr1,length=1200>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"chr1\t{del_pos0 + 1}\t.\t{del_ref}\t{del_alt}\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )

    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1200}]}
    )
    bam_path = tmp_path / "fallback.bam"
    unsorted = tmp_path / "fallback.unsorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as wb:
        # Pair 1: Clean unclipped REF pair spanning deletion:
        r1 = pysam.AlignedSegment(header)
        r1.query_name = "unclipped_ref"
        r1.query_sequence = chr1_ref[460:550]
        r1.flag = 0x1 | 0x2 | 0x20 | 0x40
        r1.reference_id = 0
        r1.reference_start = 460
        r1.mapping_quality = 60
        r1.cigarstring = "90M"
        r1.query_qualities = pysam.qualitystring_to_array("I" * 90)
        r1.next_reference_id = 0
        r1.next_reference_start = 540

        r2 = pysam.AlignedSegment(header)
        r2.query_name = "unclipped_ref"
        r2.query_sequence = chr1_ref[540:630]
        r2.flag = 0x1 | 0x2 | 0x10 | 0x80
        r2.reference_id = 0
        r2.reference_start = 540
        r2.mapping_quality = 60
        r2.cigarstring = "90M"
        r2.query_qualities = pysam.qualitystring_to_array("I" * 90)
        r2.next_reference_id = 0
        r2.next_reference_start = 460
        wb.write(r1)
        wb.write(r2)

        # Pair 2: Hard-clipped `10H80M` template -> must fail closed in BAM fallback!
        h1 = pysam.AlignedSegment(header)
        h1.query_name = "hardclipped_pair"
        h1.query_sequence = chr1_ref[470:550]
        h1.flag = 0x1 | 0x2 | 0x20 | 0x40
        h1.reference_id = 0
        h1.reference_start = 470
        h1.mapping_quality = 60
        h1.cigarstring = "10H80M"
        h1.query_qualities = pysam.qualitystring_to_array("I" * 80)
        h1.next_reference_id = 0
        h1.next_reference_start = 540

        h2 = pysam.AlignedSegment(header)
        h2.query_name = "hardclipped_pair"
        h2.query_sequence = chr1_ref[540:630]
        h2.flag = 0x1 | 0x2 | 0x10 | 0x80
        h2.reference_id = 0
        h2.reference_start = 540
        h2.mapping_quality = 60
        h2.cigarstring = "90M"
        h2.query_qualities = pysam.qualitystring_to_array("I" * 90)
        h2.next_reference_id = 0
        h2.next_reference_start = 470
        wb.write(h1)
        wb.write(h2)

    pysam.sort("-o", str(bam_path), str(unsorted))
    pysam.index(str(bam_path))

    out_dir = tmp_path / "fb_out"
    res = runner.invoke(
        map_app,
        [
            "make-reads",
            str(bam_path),
            str(vcf_path),
            "--variants",
            "indel",
            "--reference",
            str(ref_fa),
            "--bam-unclipped-fallback",
            "-o",
            str(out_dir),
        ],
    )
    assert res.exit_code == 0, res.output
    bundle = json.loads((out_dir / "fallback_wasp_data_files.json").read_text(encoding="utf-8"))
    assert bundle["step1_dispositions"]["excluded:bam_fallback_hardclipped"] == 1
    assert bundle["step1_dispositions"]["prepared_indel_fragments"] == 1


def test_real_bwa_mem_joint_with_bed_regions_and_1a_1b_modes(tmp_path: Path) -> None:
    """Run actual `bwa index` + `bwa mem` end-to-end on `--variants joint` with `--region` and JSON offsets."""
    import shutil
    import subprocess

    bwa_bin = shutil.which("bwa")
    if bwa_bin is None:
        pytest.skip("bwa not on PATH")

    chr1_ref = _make_deterministic_seq(4000, seed=808)
    snv_pos0 = 800
    snv_ref = chr1_ref[snv_pos0]
    snv_alt = "C" if snv_ref != "C" else "G"

    ins_pos0 = 2200
    ins_ref = chr1_ref[ins_pos0]
    ins_seq = "ACGTACGTACGTA"  # 13 bp insertion
    ins_alt = ins_ref + ins_seq

    ref_fa = tmp_path / "genome.fa"
    _write_indexed_fasta(ref_fa, {"chr1": chr1_ref})
    subprocess.run([bwa_bin, "index", str(ref_fa)], check=True, capture_output=True)

    vcf_path = tmp_path / "variants.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "##contig=<ID=chr1,length=4000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG_TEST\n"
        f"chr1\t{snv_pos0 + 1}\t.\t{snv_ref}\t{snv_alt}\t.\tPASS\t.\tGT\t0|1\n"
        f"chr1\t{ins_pos0 + 1}\t.\t{ins_ref}\t{ins_alt}\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )

    peaks_bed = tmp_path / "peaks.bed"
    peaks_bed.write_text(
        f"chr1\t{snv_pos0 - 50}\t{snv_pos0 + 50}\tPEAK_SNV\n"
        f"chr1\t{ins_pos0 - 50}\t{ins_pos0 + 50}\tPEAK_INDEL\n",
        encoding="utf-8",
    )

    offsets_json = tmp_path / "dev_offsets.json"
    offsets_json.write_text(
        json.dumps(
            {
                "r100": {
                    "2A_twin5p__1B_expanded_admission": {
                        "insertion": {"eta_dev_frozen": 1.033363},
                        "deletion": {"eta_dev_frozen": 1.013504},
                    }
                }
            }
        ),
        encoding="utf-8",
    )

    snv_hap_alt = chr1_ref[:snv_pos0] + snv_alt + chr1_ref[snv_pos0 + 1 :]
    ins_hap_alt = chr1_ref[: ins_pos0 + 1] + ins_seq + chr1_ref[ins_pos0 + 1 :]

    pairs: list[tuple[str, str, str]] = []
    for i in range(3):
        s0 = snv_pos0 - 40 + i * 3
        pairs.append(
            (f"bwa_snv_r_{i}", chr1_ref[s0 : s0 + 100], rc_seq(chr1_ref[s0 + 80 : s0 + 180]))
        )
        pairs.append(
            (f"bwa_snv_a_{i}", snv_hap_alt[s0 : s0 + 100], rc_seq(snv_hap_alt[s0 + 80 : s0 + 180]))
        )

    for i in range(4):
        i0 = ins_pos0 - 45 + i * 4
        pairs.append(
            (f"bwa_ind_r_{i}", chr1_ref[i0 : i0 + 100], rc_seq(chr1_ref[i0 + 95 : i0 + 195]))
        )
        pairs.append(
            (f"bwa_ind_a_{i}", ins_hap_alt[i0 : i0 + 100], rc_seq(ins_hap_alt[i0 + 95 : i0 + 195]))
        )
    # Plus 2 interior ALT reads starting inside the 13 bp insertion (`1B-only`):
    for i in range(2):
        i_int = ins_pos0 + 3 + i
        pairs.append(
            (
                f"bwa_ind_a_int_{i}",
                ins_hap_alt[i_int : i_int + 100],
                rc_seq(ins_hap_alt[i_int + 70 : i_int + 170]),
            )
        )

    fq1 = tmp_path / "R1.fq"
    fq2 = tmp_path / "R2.fq"
    _write_fastq_pairs(fq1, fq2, pairs)

    def _bwa_align(r1_p: Path, r2_p: Path, out_bam_p: Path) -> None:
        sam_res = subprocess.run(
            [bwa_bin, "mem", "-M", str(ref_fa), str(r1_p), str(r2_p)],
            check=True,
            capture_output=True,
        )
        tmp_sam = out_bam_p.with_suffix(".sam")
        tmp_sam.write_bytes(sam_res.stdout)
        pysam.sort("-o", str(out_bam_p), str(tmp_sam))
        tmp_sam.unlink(missing_ok=True)
        pysam.index(str(out_bam_p))

    orig_bam = tmp_path / "orig.bam"
    _bwa_align(fq1, fq2, orig_bam)

    out_dir = tmp_path / "bwa_wasp"
    res1 = runner.invoke(
        map_app,
        [
            "make-reads",
            str(orig_bam),
            str(vcf_path),
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--fastq-r1",
            str(fq1),
            "--fastq-r2",
            str(fq2),
            "-o",
            str(out_dir),
        ],
    )
    assert res1.exit_code == 0, res1.output

    b_json = out_dir / "orig_wasp_data_files.json"
    b_meta = json.loads(b_json.read_text(encoding="utf-8"))
    rem_bam = tmp_path / "remapped.bam"
    _bwa_align(Path(b_meta["remap_fq1"]), Path(b_meta["remap_fq2"]), rem_bam)

    filt_bam = out_dir / "orig_wasp_filt.bam"
    res2 = runner.invoke(
        map_app,
        ["filter-remapped", str(rem_bam), "--json", str(b_json), "-o", str(filt_bam)],
    )
    assert res2.exit_code == 0, res2.output

    counts_1b = out_dir / "counts_1b.tsv"
    res3 = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_path),
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--region",
            str(peaks_bed),
            "--use_region_names",
            "--emit-capture-offset",
            str(offsets_json),
            "-o",
            str(counts_1b),
        ],
    )
    assert res3.exit_code == 0, res3.output

    counts_1a = out_dir / "counts_1a.tsv"
    res4 = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_path),
            "--variants",
            "indel",
            "--reference",
            str(ref_fa),
            "--admission-mode",
            "common-support-1a",
            "-o",
            str(counts_1a),
        ],
    )
    assert res4.exit_code == 0, res4.output

    df_1b = pl.read_csv(counts_1b, separator="\t")
    assert set(df_1b["region"].to_list()) == {"PEAK_SNV", "PEAK_INDEL"}
    snv_r = df_1b.filter(pl.col("region") == "PEAK_SNV").row(0, named=True)
    ind_r = df_1b.filter(pl.col("region") == "PEAK_INDEL").row(0, named=True)
    assert (snv_r["ref_count"], snv_r["alt_count"]) == (3, 3)
    assert (ind_r["ref_count"], ind_r["alt_count"]) == (4, 6)

    df_1a = pl.read_csv(counts_1a, separator="\t")
    ind_1a = df_1a.row(0, named=True)
    assert (ind_1a["ref_count"], ind_1a["alt_count"]) == (4, 4)


def test_incomplete_search_missing_queries_and_unenumerated_mapq0_fail_closed(
    tmp_path: Path,
) -> None:
    """Verify missing counterfactual records and unenumerated `MAPQ == 0` alignments fail closed."""
    chr1_ref = _make_deterministic_seq(1600, seed=404)
    ins_pos0 = 700
    ins_ref = chr1_ref[ins_pos0]
    ins_seq = "ACGTACGTAC"
    ins_alt = ins_ref + ins_seq

    ref_fa = tmp_path / "ref.fa"
    _write_indexed_fasta(ref_fa, {"chr1": chr1_ref})
    vcf_path = tmp_path / "vars.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "##contig=<ID=chr1,length=1600>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tD1\n"
        f"chr1\t{ins_pos0 + 1}\t.\t{ins_ref}\t{ins_alt}\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )

    pairs = [("frag_ref_1", chr1_ref[660:760], rc_seq(chr1_ref[740:840]))]
    fq1 = tmp_path / "R1.fq"
    fq2 = tmp_path / "R2.fq"
    _write_fastq_pairs(fq1, fq2, pairs)
    orig_bam = tmp_path / "orig.bam"
    _simulate_linear_aligner_on_fastq(fq1, fq2, {"chr1": chr1_ref}, orig_bam)

    out_dir = tmp_path / "wasp_incomp"
    res_mk = runner.invoke(
        map_app,
        [
            "make-reads",
            str(orig_bam),
            str(vcf_path),
            "--samples",
            "D1",
            "--variants",
            "indel",
            "--reference",
            str(ref_fa),
            "--fastq-r1",
            str(fq1),
            "--fastq-r2",
            str(fq2),
            "-o",
            str(out_dir),
        ],
    )
    assert res_mk.exit_code == 0, res_mk.output
    bundle_json = out_dir / "orig_wasp_data_files.json"

    # 1) Empty / truncated `remapped.bam` missing `wasp2i|...` records -> 0 accepted!
    empty_rem = tmp_path / "empty_remap.bam"
    with pysam.AlignmentFile(str(orig_bam), "rb") as tmpl:
        with pysam.AlignmentFile(str(empty_rem), "wb", template=tmpl):
            pass
    pysam.index(str(empty_rem))
    filt_trunc = out_dir / "trunc_filt.bam"
    res_tr = runner.invoke(
        map_app,
        ["filter-remapped", str(empty_rem), "--json", str(bundle_json), "-o", str(filt_trunc)],
    )
    assert res_tr.exit_code == 0, res_tr.output
    tr_audit = json.loads(
        (out_dir / "trunc_filt.indel_filter_audit.json").read_text(encoding="utf-8")
    )
    assert tr_audit["accepted_indel_fragments"] == 0
    assert (
        tr_audit["dispositions"][
            "not_accepted:mapper_search_incomplete:missing_remapped_query_mates"
        ]
        == 1
    )

    # 2) `MAPQ == 0` with no `XA` tag on remapped query -> 0 accepted!
    bundle = json.loads(bundle_json.read_text(encoding="utf-8"))
    norm_rem = tmp_path / "norm_remap.bam"
    _simulate_linear_aligner_on_fastq(
        Path(bundle["remap_fq1"]), Path(bundle["remap_fq2"]), {"chr1": chr1_ref}, norm_rem
    )
    mapq0_rem = tmp_path / "mapq0_remap.bam"
    with pysam.AlignmentFile(str(norm_rem), "rb") as br:
        with pysam.AlignmentFile(str(mapq0_rem), "wb", template=br) as bw:
            for rec in br.fetch(until_eof=True):
                rec.mapping_quality = 0
                bw.write(rec)
    pysam.index(str(mapq0_rem))
    # 2a) `MAPQ == 0` with no `XA` tag on remapped query with `--no-v7a-repeat-completion` -> 0 accepted (fail-closed)!
    filt_mq0 = out_dir / "mq0_filt.bam"
    res_mq0 = runner.invoke(
        map_app,
        [
            "filter-remapped",
            str(mapq0_rem),
            "--json",
            str(bundle_json),
            "--no-v7a-repeat-completion",
            "-o",
            str(filt_mq0),
        ],
    )
    assert res_mq0.exit_code == 0, res_mq0.output
    mq0_audit = json.loads(
        (out_dir / "mq0_filt.indel_filter_audit.json").read_text(encoding="utf-8")
    )
    assert mq0_audit["accepted_indel_fragments"] == 0
    assert (
        mq0_audit["dispositions"][
            "not_accepted:mapper_search_incomplete:unenumerated_mapq0_multimapper"
        ]
        == 1
    )

    # 2b) With default `V7a` (`--v7a-repeat-completion`), exact whole-FASTA `16`-mer scan verifies
    # `chr1_ref` has 0 off-target paralogs and rescues the single-copy fragment!
    filt_mq0_v7a = out_dir / "mq0_v7a_filt.bam"
    res_mq0_v7a = runner.invoke(
        map_app,
        ["filter-remapped", str(mapq0_rem), "--json", str(bundle_json), "-o", str(filt_mq0_v7a)],
    )
    assert res_mq0_v7a.exit_code == 0, res_mq0_v7a.output
    mq0_v7a_audit = json.loads(
        (out_dir / "mq0_v7a_filt.indel_filter_audit.json").read_text(encoding="utf-8")
    )
    assert mq0_v7a_audit["accepted_indel_fragments"] == 1


def test_provenance_tamper_mixed_admission_and_region_dedup(tmp_path: Path) -> None:
    """Verify `@CO` provenance checks, target-specific `SNP+indel` admission, and `N=1` region dedup."""
    from wasp2.combinatorics_indels import (
        invert_observed_alt_fraction,
        predict_observed_alt_fraction,
    )

    assert predict_observed_alt_fraction(0.25, 2.0) == pytest.approx(0.40)
    assert invert_observed_alt_fraction(0.40, 2.0) == pytest.approx(0.25)

    chr1_ref = _make_deterministic_seq(2600, seed=707)
    s1_p0 = 900
    s1_ref = chr1_ref[s1_p0]
    s1_alt = "A" if s1_ref != "A" else "G"

    i1_p0 = 945
    i1_ref = chr1_ref[i1_p0]
    i1_ins = "CGATCGATCG"
    i1_alt = i1_ref + i1_ins

    ref_fa = tmp_path / "ref.fa"
    _write_indexed_fasta(ref_fa, {"chr1": chr1_ref})
    vcf_path = tmp_path / "joint.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "##contig=<ID=chr1,length=2600>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDONORZ\n"
        f"chr1\t{s1_p0 + 1}\t.\t{s1_ref}\t{s1_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n"
        f"chr1\t{i1_p0 + 1}\t.\t{i1_ref}\t{i1_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n",
        encoding="utf-8",
    )

    hap_alt = (
        chr1_ref[800:s1_p0]
        + s1_alt
        + chr1_ref[s1_p0 + 1 : i1_p0 + 1]
        + i1_ins
        + chr1_ref[i1_p0 + 1 : 1200]
    )
    # Single paired-end fragment with overlapping mates spanning BOTH `s1` and `i1`:
    fq1 = tmp_path / "R1.fq"
    fq2 = tmp_path / "R2.fq"
    _write_fastq_pairs(
        fq1,
        fq2,
        [("shared_frag_1", hap_alt[65:165], rc_seq(hap_alt[110:210]))],
    )
    orig_bam = tmp_path / "orig.bam"
    _simulate_linear_aligner_on_fastq(fq1, fq2, {"chr1": chr1_ref}, orig_bam)

    # Counting directly on unfiltered `orig_bam` MUST fail closed (`missing @CO provenance`):
    bad_cnt = runner.invoke(
        count_app,
        [
            "count-variants",
            str(orig_bam),
            str(vcf_path),
            "--samples",
            "DONORZ",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "-o",
            str(tmp_path / "bad.tsv"),
        ],
    )
    assert bad_cnt.exit_code != 0
    assert "wasp2_combinatorics_provenance" in (bad_cnt.output + str(bad_cnt.exception or ""))

    out_dir = tmp_path / "wasp_dedup"
    assert (
        runner.invoke(
            map_app,
            [
                "make-reads",
                str(orig_bam),
                str(vcf_path),
                "--samples",
                "DONORZ",
                "--variants",
                "joint",
                "--reference",
                str(ref_fa),
                "--fastq-r1",
                str(fq1),
                "--fastq-r2",
                str(fq2),
                "-o",
                str(out_dir),
            ],
        ).exit_code
        == 0
    )
    b_json = out_dir / "orig_wasp_data_files.json"
    b_meta = json.loads(b_json.read_text(encoding="utf-8"))
    rem_bam = tmp_path / "rem.bam"
    _simulate_linear_aligner_on_fastq(
        Path(b_meta["remap_fq1"]), Path(b_meta["remap_fq2"]), {"chr1": chr1_ref}, rem_bam
    )
    filt_bam = out_dir / "orig_wasp_filt.bam"
    assert (
        runner.invoke(
            map_app, ["filter-remapped", str(rem_bam), "--json", str(b_json), "-o", str(filt_bam)]
        ).exit_code
        == 0
    )

    # Counting with tampered VCF SHA-256 MUST fail closed:
    tampered_vcf = tmp_path / "tampered.vcf"
    tampered_vcf.write_text(vcf_path.read_text(encoding="utf-8") + "# extra\n", encoding="utf-8")
    bad_vcf = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(tampered_vcf),
            "--samples",
            "DONORZ",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "-o",
            str(tmp_path / "bad2.tsv"),
        ],
    )
    assert bad_vcf.exit_code != 0
    assert "SHA-256" in (bad_vcf.output + str(bad_vcf.exception or ""))

    # Region-level aggregate (`--region peak.bed`) MUST count `N = 1` physical fragment (NOT 2!):
    peak_bed = tmp_path / "peak.bed"
    peak_bed.write_text("chr1\t880\t990\tSHARED_PEAK\n", encoding="utf-8")
    reg_tsv = out_dir / "reg_counts.tsv"
    res_reg = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_path),
            "--samples",
            "DONORZ",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--region",
            str(peak_bed),
            "--use_region_names",
            "-o",
            str(reg_tsv),
        ],
    )
    assert res_reg.exit_code == 0, res_reg.output
    df_reg = pl.read_csv(reg_tsv, separator="\t")
    assert int((df_reg["ref_count"] + df_reg["alt_count"]).sum()) == 1


def test_adjacent_990bp_focal_indels_disjoint_cluster_ownership(tmp_path: Path) -> None:
    """Two focal indels separated by 990 bp (`900 < 990 <= 1050`) must form disjoint
    `capture_lo0..capture_hi0` clusters (`0` `spans_multiple_distant_clusters` drops) while
    retaining the neighbor as a non-focal background site inside each 600 bp flank."""
    from wasp2.combinatorics_indels import parse_vcf_for_combinatorics

    chr1_ref = _make_deterministic_seq(4200, seed=990)
    ref_fa = tmp_path / "ref990.fa"
    _write_indexed_fasta(ref_fa, {"chr1": chr1_ref})

    p1 = 1500
    p2 = 2490  # exact 990 bp separation (`901..1050` boundary band!)
    vcf_path = tmp_path / "adj990.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "##contig=<ID=chr1,length=4200>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDONOR1\n"
        f"chr1\t{p1 + 1}\t.\t{chr1_ref[p1]}\t{chr1_ref[p1]}ACGTACGT\t.\tPASS\t.\tGT:PS\t0|1:1\n"
        f"chr1\t{p2 + 1}\t.\t{chr1_ref[p2]}\t{chr1_ref[p2]}TGCATGCA\t.\tPASS\t.\tGT:PS\t1|0:1\n",
        encoding="utf-8",
    )

    parsed = parse_vcf_for_combinatorics(
        variant_file=vcf_path,
        ref_path=ref_fa,
        contig_lengths={"chr1": len(chr1_ref)},
        selected_sample="DONOR1",
        max_indel_len=20,
        variants_mode="indel",
    )
    clusters = parsed["clusters"]
    assert len(clusters) == 2
    assert clusters[0]["capture_hi0"] < clusters[1]["capture_lo0"]
    assert clusters[0]["focal_locus_ids"] == [
        f"chr1:{p1 + 1}:{chr1_ref[p1]}:{chr1_ref[p1]}ACGTACGT"
    ]
    assert clusters[1]["focal_locus_ids"] == [
        f"chr1:{p2 + 1}:{chr1_ref[p2]}:{chr1_ref[p2]}TGCATGCA"
    ]
    # Each cluster still includes the neighbor inside `[window_start0, window_end0)` as non-focal background (`s[5] == False`):
    c0_by_pos = {int(s[0]): bool(s[5]) for s in clusters[0]["sites"]}
    c1_by_pos = {int(s[0]): bool(s[5]) for s in clusters[1]["sites"]}
    assert c0_by_pos == {p1: True, p2: False}
    assert c1_by_pos == {p1: False, p2: True}
