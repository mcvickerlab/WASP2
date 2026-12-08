"""End-to-end tests for single-end 1-20 bp indel combinatorics remapping and counting."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import polars as pl
import pysam
import pytest

from wasp2.combinatorics_indels import (
    run_combinatorics_count_variants,
    run_combinatorics_filter_remapped,
    run_combinatorics_make_reads,
)


def _rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def _make_nonrepetitive_seq(length: int, seed: int = 17) -> str:
    bases = "ACGT"
    out: list[str] = []
    x = seed
    for i in range(length):
        x = (1103515245 * x + 12345 + i * 31) & 0x7FFFFFFF
        b = bases[(x >> 16) & 3]
        if len(out) >= 2 and out[-1] == b and out[-2] == b:
            b = bases[((x >> 16) + 1) & 3]
        out.append(b)
    return "".join(out)


def _write_indexed_fasta(path: Path, contigs: dict[str, str]) -> Path:
    with path.open("w", encoding="ascii") as h:
        for name, seq in contigs.items():
            h.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                h.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(path))
    return path


def _write_phased_vcf(
    path: Path, chrom: str, pos1: int, ref: str, alt: str, sample: str = "S1"
) -> Path:
    text = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={chrom},length=20000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
        f"{chrom}\t{pos1}\t.\t{ref}\t{alt}\t100\tPASS\t.\tGT\t0|1\n"
    )
    path.write_text(text, encoding="ascii")
    return path


def _find_bwa() -> str | None:
    for cand in (
        shutil.which("bwa"),
        "/opt/homebrew/bin/bwa",
    ):
        if cand and Path(cand).is_file():
            return cand
    return None


@pytest.mark.parametrize(
    ("label", "ref_al", "alt_al", "use_fastq"),
    [
        ("del_5bp_fq", "ACGTAC", "A", True),
        ("ins_10bp_fq", "A", "ACGTTGCATGC", True),
        ("del_20bp_bam_fb", "A" + "CGATGCTAGCTAGCATGCAT", "A", False),
    ],
)
def test_single_end_indel_make_filter_count_e2e(
    tmp_path: Path, label: str, ref_al: str, alt_al: str, use_fastq: bool
) -> None:
    bwa_exe = _find_bwa()
    if bwa_exe is None:
        pytest.skip("bwa binary not available on PATH")

    base_seq = _make_nonrepetitive_seq(4000, seed=101 + len(label))
    pos0 = 2000
    ref_seq = base_seq[:pos0] + ref_al + base_seq[pos0 + len(ref_al) :]
    alt_hap = base_seq[:pos0] + alt_al + base_seq[pos0 + len(ref_al) :]

    ref_fa = _write_indexed_fasta(tmp_path / f"{label}.fa", {"chr1": ref_seq})
    subprocess.run([bwa_exe, "index", str(ref_fa)], check=True, capture_output=True)
    vcf = _write_phased_vcf(tmp_path / f"{label}.vcf", "chr1", pos0 + 1, ref_al, alt_al)

    read_len = 100
    reads: list[tuple[str, str, str]] = []
    for i in range(6):
        start = pos0 - 35 - i * 2
        seq_r = ref_seq[start : start + read_len]
        if i % 2 == 1:
            seq_r = _rc(seq_r)
        reads.append((f"ref_se_{i}", seq_r, "I" * len(seq_r)))
    for i in range(6):
        start = pos0 - 35 - i * 2
        seq_a = alt_hap[start : start + read_len]
        if i % 2 == 1:
            seq_a = _rc(seq_a)
        reads.append((f"alt_se_{i}", seq_a, "I" * len(seq_a)))
    # Non-overlapping control read far away
    ctrl_seq = ref_seq[500 : 500 + read_len]
    reads.append(("ctrl_se_0", ctrl_seq, "I" * read_len))

    fq1 = tmp_path / f"{label}_r1.fq"
    with fq1.open("w", encoding="ascii") as h:
        for qn, sq, ql in reads:
            h.write(f"@{qn}\n{sq}\n+\n{ql}\n")

    raw_sam = tmp_path / f"{label}_orig.sam"
    with raw_sam.open("wb") as os_h:
        subprocess.run(
            [bwa_exe, "mem", "-M", str(ref_fa), str(fq1)],
            stdout=os_h,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    orig_bam = tmp_path / f"{label}_orig.bam"
    pysam.sort("-o", str(orig_bam), str(raw_sam))
    pysam.index(str(orig_bam))

    out_dir = tmp_path / f"out_{label}"
    bundle = run_combinatorics_make_reads(
        bam_file=str(orig_bam),
        variant_file=str(vcf),
        reference=str(ref_fa),
        variants_mode="indel",
        samples=["S1"],
        out_dir=str(out_dir),
        fastq_r1=str(fq1) if use_fastq else None,
        fastq_r2=None,
        bam_unclipped_fallback=not use_fastq,
        is_paired=False,
        threads=2,
    )
    assert bundle["is_paired"] is False
    assert bundle["remap_fq2"] is None
    assert Path(bundle["remap_fq1"]).stat().st_size > 0

    rem_sam = tmp_path / f"{label}_remap.sam"
    with rem_sam.open("wb") as os_h:
        subprocess.run(
            [
                bwa_exe,
                "mem",
                "-M",
                "-h",
                "64,64",
                "-L",
                "5,5",
                str(ref_fa),
                str(bundle["remap_fq1"]),
            ],
            stdout=os_h,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    rem_bam = tmp_path / f"{label}_remap.bam"
    pysam.sort("-o", str(rem_bam), str(rem_sam))

    filt_bam = out_dir / f"{label}_wasp_filt.bam"
    json_path = out_dir / f"{orig_bam.stem}_wasp_data_files.json"
    run_combinatorics_filter_remapped(
        remapped_bam=str(rem_bam),
        wasp_data_json=str(json_path),
        wasp_out_bam=str(filt_bam),
        threads=2,
    )

    counts_tsv = out_dir / f"{label}_counts.tsv"
    run_combinatorics_count_variants(
        bam_file=str(filt_bam),
        variant_file=str(vcf),
        reference=str(ref_fa),
        variants_mode="indel",
        samples=["S1"],
        out_file=str(counts_tsv),
    )

    df = pl.read_csv(counts_tsv, separator="\t")
    assert df.height == 1
    assert int(df["ref_count"][0]) == 6
    assert int(df["alt_count"][0]) == 6
    assert int(df["other_count"][0]) == 0

    # Non-overlapping control read must stay untouched in filtered BAM
    with pysam.AlignmentFile(str(filt_bam), "rb") as bf:
        kept_qnames = {r.query_name for r in bf.fetch(until_eof=True)}
    assert "ctrl_se_0" in kept_qnames


def test_single_end_paralog_decoy_is_rejected(tmp_path: Path) -> None:
    bwa_exe = _find_bwa()
    if bwa_exe is None:
        pytest.skip("bwa binary not available on PATH")

    base_seq = _make_nonrepetitive_seq(4000, seed=777)
    pos0 = 2000
    ref_al = "ACGTAC"
    alt_al = "A"
    ref_seq = base_seq[:pos0] + ref_al + base_seq[pos0 + len(ref_al) :]
    alt_hap = base_seq[:pos0] + alt_al + base_seq[pos0 + len(ref_al) :]
    # Exact paralog decoy on chr2 matching the ALT allele haplotype window
    decoy_seq = (
        _make_nonrepetitive_seq(1000, seed=99)
        + alt_hap[pos0 - 250 : pos0 + 250]
        + _make_nonrepetitive_seq(1000, seed=199)
    )

    ref_fa = _write_indexed_fasta(tmp_path / "paralog.fa", {"chr1": ref_seq, "chr2": decoy_seq})
    subprocess.run([bwa_exe, "index", str(ref_fa)], check=True, capture_output=True)
    vcf = _write_phased_vcf(tmp_path / "paralog.vcf", "chr1", pos0 + 1, ref_al, alt_al)

    fq1 = tmp_path / "paralog_r1.fq"
    seq_r = ref_seq[pos0 - 40 : pos0 + 60]
    fq1.write_text(f"@paralog_ref_0\n{seq_r}\n+\n{'I' * len(seq_r)}\n", encoding="ascii")

    raw_sam = tmp_path / "paralog_orig.sam"
    with raw_sam.open("wb") as os_h:
        subprocess.run(
            [bwa_exe, "mem", "-M", str(ref_fa), str(fq1)],
            stdout=os_h,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    orig_bam = tmp_path / "paralog_orig.bam"
    pysam.sort("-o", str(orig_bam), str(raw_sam))
    pysam.index(str(orig_bam))

    out_dir = tmp_path / "out_paralog"
    bundle = run_combinatorics_make_reads(
        bam_file=str(orig_bam),
        variant_file=str(vcf),
        reference=str(ref_fa),
        variants_mode="indel",
        samples=["S1"],
        out_dir=str(out_dir),
        fastq_r1=str(fq1),
        is_paired=False,
        threads=2,
    )
    rem_sam = tmp_path / "paralog_remap.sam"
    with rem_sam.open("wb") as os_h:
        subprocess.run(
            [
                bwa_exe,
                "mem",
                "-M",
                "-h",
                "64,64",
                "-L",
                "5,5",
                str(ref_fa),
                str(bundle["remap_fq1"]),
            ],
            stdout=os_h,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    rem_bam = tmp_path / "paralog_remap.bam"
    pysam.sort("-o", str(rem_bam), str(rem_sam))

    filt_bam = out_dir / "paralog_wasp_filt.bam"
    json_path = out_dir / f"{orig_bam.stem}_wasp_data_files.json"
    run_combinatorics_filter_remapped(
        remapped_bam=str(rem_bam),
        wasp_data_json=str(json_path),
        wasp_out_bam=str(filt_bam),
        threads=2,
    )

    counts_tsv = out_dir / "paralog_counts.tsv"
    run_combinatorics_count_variants(
        bam_file=str(filt_bam),
        variant_file=str(vcf),
        reference=str(ref_fa),
        variants_mode="indel",
        samples=["S1"],
        out_file=str(counts_tsv),
    )
    df = pl.read_csv(counts_tsv, separator="\t")
    assert int(df["ref_count"][0]) == 0
    assert int(df["alt_count"][0]) == 0
