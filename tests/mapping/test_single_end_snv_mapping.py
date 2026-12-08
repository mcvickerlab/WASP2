"""End-to-end regression tests for single-end SNV mapping (Commit A4).

Verifies:
1. Forward and reverse single-end reads across 36, 50, 100, and 150 bp lengths.
2. Spliced single-end RNA reads (`CIGAR N` skipped-intron SNVs stay in `keep.bam`).
3. Cross-contig paralog decoy rejection on single-end remaps (`Commit A1` reference identity).
4. Multi-sample single-end remapping (`--samples S1,S2`).
5. Duplicate single-end primary QNAME fail-closed rejection.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pysam
import pytest

from counting.run_counting import run_count_variants
from mapping.run_mapping import run_make_remap_reads, run_wasp_filt


def _tool_env() -> dict[str, str]:
    env = os.environ.copy()
    return env


def _have_tools() -> bool:
    env_path = _tool_env()["PATH"]
    return all(
        shutil.which(t, path=env_path) is not None for t in ("samtools", "bgzip", "tabix", "bwa")
    )


def _det_seq(length: int, seed: int) -> str:
    bases = "ACGT"
    state = seed & 0xFFFFFFFF
    out = []
    for _ in range(length):
        state = (1664525 * state + 1013904223) & 0xFFFFFFFF
        out.append(bases[(state >> 16) & 3])
    return "".join(out)


def _write_vcf_gz(
    vcf_gz: Path,
    contigs: list[tuple[str, int]],
    rows: list[tuple],
    samples: list[str] | None = None,
) -> None:
    if samples is None:
        samples = ["S1"]
    vcf_txt = vcf_gz.with_suffix("")
    lines = [
        "##fileformat=VCFv4.2",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    ]
    for c, ln in contigs:
        lines.append(f"##contig=<ID={c},length={ln}>")
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples))
    for row in rows:
        chrom, pos1, ref, alt, *gts = row
        lines.append(f"{chrom}\t{pos1}\t.\t{ref}\t{alt}\t99\tPASS\t.\tGT\t" + "\t".join(gts))
    vcf_txt.write_text("\n".join(lines) + "\n", encoding="utf-8")
    subprocess.check_call(["bgzip", "-f", str(vcf_txt)], env=_tool_env())
    subprocess.check_call(["tabix", "-f", "-p", "vcf", str(vcf_gz)], env=_tool_env())


@pytest.mark.skipif(not _have_tools(), reason="Requires samtools, bgzip, tabix, and bwa")
@pytest.mark.parametrize("read_len", [36, 50, 100, 150])
def test_single_end_snv_make_reads_bwa_filter_and_count_end_to_end(
    tmp_path: Path, read_len: int, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Single-end forward & reverse reads retain unbiased REF/ALT reads and reject paralog-biased reads."""
    monkeypatch.setenv("PATH", _tool_env()["PATH"])
    ref1 = _det_seq(3000, seed=9401 + read_len)
    pos0 = 1000
    rb = ref1[pos0]
    ab = {"A": "G", "G": "A", "C": "T", "T": "C"}[rb]

    # Second locus at pos0=2000 has an exact ALT paralog decoy on chr_decoy so ALT-swapped REF read
    # jumps to chr_decoy (same coordinate 2000 - half!) and MUST be rejected by single-end Commit A1!
    bias_pos0 = 2000
    brb = ref1[bias_pos0]
    bab = {"A": "G", "G": "A", "C": "T", "T": "C"}[brb]
    decoy_chars = list(_det_seq(3000, seed=99001 + read_len))
    # Embed exact ALT window around bias_pos0 on chr_decoy so swapped read maps preferentially to chr_decoy!
    w_s = bias_pos0 - 250
    w_e = bias_pos0 + 250
    for k in range(w_s, w_e):
        decoy_chars[k] = bab if k == bias_pos0 else ref1[k]
    ref_decoy = "".join(decoy_chars)

    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref1}\n>chr_decoy\n{ref_decoy}\n", encoding="utf-8")
    subprocess.check_call(["samtools", "faidx", str(fa)], env=_tool_env())
    subprocess.check_call(
        ["bwa", "index", str(fa)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        env=_tool_env(),
    )

    vcf_gz = tmp_path / "se.vcf.gz"
    _write_vcf_gz(
        vcf_gz,
        [("chr1", 3000), ("chr_decoy", 3000)],
        [
            ("chr1", pos0 + 1, rb, ab, "0|1"),
            ("chr1", bias_pos0 + 1, brb, bab, "0|1"),
        ],
    )

    half = read_len // 2
    st0 = pos0 - half
    ref_read = ref1[st0 : st0 + read_len]
    alt_read = ref1[st0:pos0] + ab + ref1[pos0 + 1 : st0 + read_len]

    bst0 = bias_pos0 - half
    bias_ref_read = ref1[bst0 : bst0 + read_len]

    unsorted = tmp_path / "se.unsorted.bam"
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 3000}, {"SN": "chr_decoy", "LN": 3000}]}
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as bf:
        for qn, flg, start0, seq, cig in [
            ("se_fwd_ref", 0, st0, ref_read, [(0, read_len)]),
            ("se_rev_alt", 16, st0, alt_read, [(0, read_len)]),
            ("se_nonvar_keep", 0, 300, ref1[300 : 300 + read_len], [(0, read_len)]),
            # Spliced single-end read skipping over pos0 inside 400N intron -> must stay in keep.bam!
            (
                "se_spliced_intron_keep",
                0,
                pos0 - 200,
                ref1[pos0 - 200 : pos0 - 200 + half]
                + ref1[pos0 + 200 : pos0 + 200 + (read_len - half)],
                [(0, half), (3, 400 - half), (0, read_len - half)],
            ),
            # Duplicate colliding single-end primary QNAME -> must fail closed!
            ("se_dup_bad", 0, st0, ref_read, [(0, read_len)]),
            ("se_dup_bad", 16, st0, ref_read, [(0, read_len)]),
            # Paralog-competing locus read
            ("se_paralog_biased", 0, bst0, bias_ref_read, [(0, read_len)]),
        ]:
            r = pysam.AlignedSegment(bf.header)
            r.query_name = qn
            r.query_sequence = seq
            r.flag = flg
            r.reference_id = 0
            r.reference_start = start0
            r.mapping_quality = 60
            r.cigar = cig
            r.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            bf.write(r)

    bam_in = tmp_path / "se.bam"
    subprocess.check_call(["samtools", "sort", "-o", str(bam_in), str(unsorted)], env=_tool_env())
    subprocess.check_call(["samtools", "index", str(bam_in)], env=_tool_env())

    mdir = tmp_path / "make"
    mdir.mkdir()
    wjson = tmp_path / "wasp.json"
    run_make_remap_reads(
        bam_file=str(bam_in),
        variant_file=str(vcf_gz),
        samples=["S1"],
        out_dir=str(mdir),
        out_json=str(wjson),
    )
    meta = json.loads(wjson.read_text(encoding="utf-8"))
    assert meta["is_paired"] is False
    assert meta["remap_fq2"] is None

    with pysam.AlignmentFile(meta["keep_bam"], "rb") as kf:
        keep_names = {r.query_name for r in kf.fetch(until_eof=True)}
    assert keep_names == {"se_nonvar_keep", "se_spliced_intron_keep"}

    # Remap single-end FASTQ with BWA-MEM (for <50 bp ultra-short reads, BWA-MEM's default -k 19
    # seed exceeds an 18+1+17 midpoint-SNV split, so use -k 15 -T 20 when read_len < 50).
    bwa_cmd = ["bwa", "mem"]
    if read_len < 50:
        bwa_cmd.extend(["-k", "15", "-T", "20"])
    bwa_cmd.extend([str(fa), meta["remap_fq1"]])
    sam_bytes = subprocess.check_output(
        bwa_cmd,
        stderr=subprocess.DEVNULL,
        env=_tool_env(),
    )
    remap_bam = tmp_path / "remap.bam"
    p = subprocess.Popen(
        ["samtools", "sort", "-o", str(remap_bam), "-"], stdin=subprocess.PIPE, env=_tool_env()
    )
    p.communicate(sam_bytes)
    assert p.returncode == 0
    subprocess.check_call(["samtools", "index", str(remap_bam)], env=_tool_env())

    final_bam = tmp_path / "final.bam"
    run_wasp_filt(
        remapped_bam=str(remap_bam), wasp_data_json=str(wjson), wasp_out_bam=str(final_bam)
    )

    with pysam.AlignmentFile(str(final_bam), "rb") as fbf:
        final_names = {r.query_name for r in fbf.fetch(until_eof=True)}

    assert "se_fwd_ref" in final_names
    assert "se_rev_alt" in final_names
    assert "se_nonvar_keep" in final_names
    assert "se_spliced_intron_keep" in final_names
    assert "se_dup_bad" not in final_names
    # se_paralog_biased's ALT swapped read maps to chr_decoy (or multimaps MAPQ 0 / wrong contig) -> rejected!
    assert "se_paralog_biased" not in final_names

    counts_tsv = tmp_path / "counts.tsv"
    run_count_variants(
        bam_file=str(final_bam),
        variant_file=str(vcf_gz),
        samples=["S1"],
        out_file=str(counts_tsv),
    )
    rows = [
        ln.split("\t") for ln in counts_tsv.read_text(encoding="utf-8").strip().splitlines()[1:]
    ]
    by_pos = {int(r[2]): (int(r[-3]), int(r[-2])) for r in rows}
    assert by_pos[pos0 + 1] == (1, 1)
    assert by_pos[bias_pos0 + 1] == (0, 0)


@pytest.mark.skipif(not _have_tools(), reason="Requires samtools, bgzip, tabix, and bwa")
def test_single_end_multi_sample_snv_remapping(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Multi-sample (--samples S1,S2) single-end SNV make-reads + filter-remapped works end-to-end."""
    monkeypatch.setenv("PATH", _tool_env()["PATH"])
    ref1 = _det_seq(2000, seed=9555)
    pos0 = 800
    rb = ref1[pos0]
    ab = {"A": "G", "G": "A", "C": "T", "T": "C"}[rb]

    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref1}\n", encoding="utf-8")
    subprocess.check_call(["samtools", "faidx", str(fa)], env=_tool_env())
    subprocess.check_call(
        ["bwa", "index", str(fa)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        env=_tool_env(),
    )

    vcf_gz = tmp_path / "multi_se.vcf.gz"
    _write_vcf_gz(
        vcf_gz,
        [("chr1", 2000)],
        [("chr1", pos0 + 1, rb, ab, "0|1", "0|0")],
        samples=["S1", "S2"],
    )

    bam_in = tmp_path / "multi_se.bam"
    with pysam.AlignmentFile(
        str(bam_in), "wb", header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 2000}]}
    ) as bf:
        r = pysam.AlignedSegment(bf.header)
        r.query_name = "ms_se_read"
        r.query_sequence = ref1[pos0 - 50 : pos0 + 50]
        r.flag = 0
        r.reference_id = 0
        r.reference_start = pos0 - 50
        r.mapping_quality = 60
        r.cigar = [(0, 100)]
        r.query_qualities = pysam.qualitystring_to_array("I" * 100)
        bf.write(r)
    subprocess.check_call(["samtools", "index", str(bam_in)], env=_tool_env())

    mdir = tmp_path / "make"
    mdir.mkdir()
    wjson = tmp_path / "wasp.json"
    run_make_remap_reads(
        bam_file=str(bam_in),
        variant_file=str(vcf_gz),
        samples=["S1", "S2"],
        out_dir=str(mdir),
        out_json=str(wjson),
    )
    meta = json.loads(wjson.read_text(encoding="utf-8"))
    sam_bytes = subprocess.check_output(
        ["bwa", "mem", str(fa), meta["remap_fq1"]], stderr=subprocess.DEVNULL, env=_tool_env()
    )
    remap_bam = tmp_path / "remap.bam"
    p = subprocess.Popen(
        ["samtools", "sort", "-o", str(remap_bam), "-"], stdin=subprocess.PIPE, env=_tool_env()
    )
    p.communicate(sam_bytes)
    assert p.returncode == 0
    subprocess.check_call(["samtools", "index", str(remap_bam)], env=_tool_env())

    final_bam = tmp_path / "final.bam"
    run_wasp_filt(
        remapped_bam=str(remap_bam), wasp_data_json=str(wjson), wasp_out_bam=str(final_bam)
    )
    with pysam.AlignmentFile(str(final_bam), "rb") as fbf:
        kept = [r.query_name for r in fbf.fetch(until_eof=True)]
    assert kept == ["ms_se_read"]
