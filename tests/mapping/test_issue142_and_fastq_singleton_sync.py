"""Regression tests for GitHub Issue #142, multithreaded paired-FASTQ synchronization,
and singleton / duplicate-same-mate / secondary / supplementary record handling.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pysam
import pytest

from counting.run_counting import run_count_variants
from mapping.run_mapping import run_make_remap_reads, run_make_remap_reads_unified, run_wasp_filt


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


def _fastq_records(fq_path: Path) -> list[tuple[str, str, str]]:
    if not fq_path.exists() or fq_path.stat().st_size == 0:
        return []
    recs = []
    with open(fq_path, encoding="utf-8") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            s = fh.readline().strip()
            _p = fh.readline()
            q = fh.readline().strip()
            recs.append((h.strip().lstrip("@").split()[0], s, q))
    return recs


@pytest.mark.skipif(not _have_tools(), reason="Requires samtools, bgzip, tabix, and bwa")
@pytest.mark.parametrize("gt", ["0|1", "1|0"])
def test_issue_142_phased_vcf_retains_valid_ref_and_alt_reads_end_to_end(
    tmp_path: Path, gt: str, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Issue #142 regression: phased het VCF must emit expected_total=1 (_1_1) and retain REF & ALT pairs."""
    monkeypatch.setenv("PATH", _tool_env()["PATH"])
    ref_str = _det_seq(2400, seed=14299)
    pos0 = 499
    ref_b = ref_str[pos0]
    alt_b = {"A": "G", "G": "A", "C": "T", "T": "C"}[ref_b]

    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{ref_str}\n", encoding="utf-8")
    subprocess.check_call(["samtools", "faidx", str(fa)], env=_tool_env())
    subprocess.check_call(
        ["bwa", "index", str(fa)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        env=_tool_env(),
    )

    vcf_gz = tmp_path / "v.vcf.gz"
    _write_vcf_gz(vcf_gz, [("chr1", 2400)], [("chr1", 500, ref_b, alt_b, gt)])

    alt_read_seq = ref_str[450:499] + alt_b + ref_str[500:550]
    bam_in = tmp_path / "in.bam"
    with pysam.AlignmentFile(
        str(bam_in), "wb", header={"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 2400}]}
    ) as bf:
        for qname, r1_seq in [("pair_ref", ref_str[450:550]), ("pair_alt", alt_read_seq)]:
            for flg, st, nst, tl, sq in [
                (99, 450, 700, 350, r1_seq),
                (147, 700, 450, -350, ref_str[700:800]),
            ]:
                r = pysam.AlignedSegment(bf.header)
                r.query_name = qname
                r.query_sequence = sq
                r.flag = flg
                r.reference_id = 0
                r.reference_start = st
                r.mapping_quality = 60
                r.cigar = [(0, 100)]
                r.next_reference_id = 0
                r.next_reference_start = nst
                r.template_length = tl
                r.query_qualities = pysam.qualitystring_to_array("I" * 100)
                bf.write(r)
    bam_sorted = tmp_path / "in.sorted.bam"
    subprocess.check_call(["samtools", "sort", "-o", str(bam_sorted), str(bam_in)], env=_tool_env())
    subprocess.check_call(["samtools", "index", str(bam_sorted)], env=_tool_env())

    make_dir = tmp_path / "make"
    make_dir.mkdir()
    wjson = tmp_path / "wasp.json"
    run_make_remap_reads(
        bam_file=str(bam_sorted),
        variant_file=str(vcf_gz),
        samples=["S1"],
        out_dir=str(make_dir),
        out_json=str(wjson),
    )

    r1_recs = _fastq_records(make_dir / "in.sorted_swapped_alleles_r1.fq")
    r2_recs = _fastq_records(make_dir / "in.sorted_swapped_alleles_r2.fq")
    assert len(r1_recs) == 2 and len(r2_recs) == 2
    for (h1, _, _), (h2, _, _) in zip(r1_recs, r2_recs):
        assert h1[:-2] == h2[:-2]
        assert h1[:-2].endswith("_1_1")

    sam_bytes = subprocess.check_output(
        [
            "bwa",
            "mem",
            "-I",
            "350,35",
            str(fa),
            str(make_dir / "in.sorted_swapped_alleles_r1.fq"),
            str(make_dir / "in.sorted_swapped_alleles_r2.fq"),
        ],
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

    counts_tsv = tmp_path / "counts.tsv"
    run_count_variants(
        bam_file=str(final_bam),
        variant_file=str(vcf_gz),
        samples=["S1"],
        out_file=str(counts_tsv),
    )
    lines = counts_tsv.read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 2
    cols = lines[1].split("\t")
    # ref_count == 1 and alt_count == 1!
    assert int(cols[-3]) == 1 and int(cols[-2]) == 1


@pytest.mark.skipif(not _have_tools(), reason="Requires samtools, bgzip, tabix, and bwa")
def test_multithreaded_8chrom_parallel_fastq_writes_stay_strictly_synchronized(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Concurrent Rayon chromosome workers (chr1..chr8, 4,800 pairs) must never interleave R1 and R2."""
    monkeypatch.setenv("PATH", _tool_env()["PATH"])
    n_chroms = 8
    pairs_per_chrom = 600
    chroms = [(f"chr{i}", 20000) for i in range(1, n_chroms + 1)]
    seqs = {c: _det_seq(clen, seed=5000 + idx) for idx, (c, clen) in enumerate(chroms)}

    vcf_rows = []
    for c, _ in chroms:
        for p_idx in range(pairs_per_chrom):
            pos0 = 200 + p_idx * 25
            rb = seqs[c][pos0]
            ab = {"A": "G", "G": "A", "C": "T", "T": "C"}[rb]
            vcf_rows.append((c, pos0 + 1, rb, ab, "0|1"))
    vcf_gz = tmp_path / "multi_chrom.vcf.gz"
    _write_vcf_gz(vcf_gz, chroms, vcf_rows)

    unsorted = tmp_path / "unsorted.bam"
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": c, "LN": clen} for c, clen in chroms]}
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as bf:
        for tid, (c, _) in enumerate(chroms):
            s = seqs[c]
            for p_idx in range(pairs_per_chrom):
                pos0 = 200 + p_idx * 25
                for flg, st, nst, tl in [
                    (99, pos0 - 20, pos0 + 60, 130),
                    (147, pos0 + 60, pos0 - 20, -130),
                ]:
                    r = pysam.AlignedSegment(bf.header)
                    r.query_name = f"{c}_p_{p_idx}"
                    r.query_sequence = s[st : st + 50]
                    r.flag = flg
                    r.reference_id = tid
                    r.reference_start = st
                    r.mapping_quality = 60
                    r.cigar = [(0, 50)]
                    r.next_reference_id = tid
                    r.next_reference_start = nst
                    r.template_length = tl
                    r.query_qualities = pysam.qualitystring_to_array("I" * 50)
                    bf.write(r)
    bam_in = tmp_path / "multi_chrom.bam"
    subprocess.check_call(["samtools", "sort", "-o", str(bam_in), str(unsorted)], env=_tool_env())
    subprocess.check_call(["samtools", "index", str(bam_in)], env=_tool_env())

    for trial in range(5):
        mdir = tmp_path / f"make_t{trial}"
        mdir.mkdir()
        run_make_remap_reads(
            bam_file=str(bam_in),
            variant_file=str(vcf_gz),
            samples=["S1"],
            out_dir=str(mdir),
            threads=8,
        )
        r1 = _fastq_records(mdir / "multi_chrom_swapped_alleles_r1.fq")
        r2 = _fastq_records(mdir / "multi_chrom_swapped_alleles_r2.fq")
        assert len(r1) == n_chroms * pairs_per_chrom
        assert len(r2) == n_chroms * pairs_per_chrom
        for idx, ((h1, _, _), (h2, _, _)) in enumerate(zip(r1, r2)):
            assert h1.endswith("/1") and h2.endswith("/2")
            assert h1[:-2] == h2[:-2], f"Desync at trial {trial}, record {idx}: {h1} vs {h2}"


@pytest.mark.skipif(not _have_tools(), reason="Requires samtools, bgzip, tabix, and bwa")
def test_singletons_duplicate_same_mates_and_secondary_alignments_never_corrupt_pairs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Singletons, duplicate same-mate records, malformed mate bits, and colliding duplicate pairs
    must be rejected cleanly while preserving valid pairs (including pairs with secondary/supplementary hits).
    """
    monkeypatch.setenv("PATH", _tool_env()["PATH"])
    s1 = _det_seq(5000, seed=7701)
    pos0 = 500
    rb = s1[pos0]
    ab = {"A": "G", "G": "A", "C": "T", "T": "C"}[rb]

    vcf_1s = tmp_path / "v1.vcf.gz"
    _write_vcf_gz(vcf_1s, [("chr1", 5000)], [("chr1", pos0 + 1, rb, ab, "0|1")], samples=["S1"])

    vcf_2s = tmp_path / "v2.vcf.gz"
    _write_vcf_gz(
        vcf_2s,
        [("chr1", 5000)],
        [("chr1", pos0 + 1, rb, ab, "0|1", "1|0")],
        samples=["S1", "S2"],
    )

    unsorted = tmp_path / "edge.unsorted.bam"
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 5000}]}
    records_spec = [
        # Valid proper pair #1
        ("good_pair_1", 99, pos0 - 20, pos0 + 80, 150),
        ("good_pair_1", 147, pos0 + 80, pos0 - 20, -150),
        # Valid proper pair #2 + secondary (0x100) + supplementary (0x800) alignments
        ("good_with_sec_supp", 99, pos0 - 20, pos0 + 80, 150),
        ("good_with_sec_supp", 99 | 0x100, pos0 - 15, pos0 + 80, 145),
        ("good_with_sec_supp", 147 | 0x800, pos0 + 90, pos0 - 20, -160),
        ("good_with_sec_supp", 147, pos0 + 80, pos0 - 20, -150),
        # Unpaired singleton (flag=0)
        ("bad_singleton", 0, pos0 - 20, -1, 0),
        # Orphaned R1 without mate
        ("bad_orphan_r1", 99, pos0 - 20, pos0 + 80, 150),
        # Duplicate same-mate records (two R1s with flag=99!)
        ("bad_dup_r1", 99, pos0 - 20, pos0 + 80, 150),
        ("bad_dup_r1", 99, pos0 - 15, pos0 + 80, 145),
        # Duplicate same-mate records (two R2s with flag=147!)
        ("bad_dup_r2", 147, pos0 - 20, pos0 + 80, -150),
        ("bad_dup_r2", 147, pos0 - 10, pos0 + 80, -140),
        # Malformed paired flags: both R1 and R2 bits set (0x40 | 0x80 | 0x3 = 195)
        ("bad_both_mate_bits", 195, pos0 - 20, pos0 + 80, 150),
        ("bad_both_mate_bits", 147, pos0 + 80, pos0 - 20, -150),
        # Malformed paired flags: neither R1 nor R2 bit set (0x3)
        ("bad_neither_mate_bit", 3, pos0 - 20, pos0 + 80, 150),
        ("bad_neither_mate_bit", 147, pos0 + 80, pos0 - 20, -150),
        # Colliding duplicate primary pairs sharing QNAME (4 primary records!)
        ("bad_quad_primary", 99, pos0 - 20, pos0 + 80, 150),
        ("bad_quad_primary", 147, pos0 + 80, pos0 - 20, -150),
        ("bad_quad_primary", 99, pos0 - 18, pos0 + 82, 150),
        ("bad_quad_primary", 147, pos0 + 82, pos0 - 18, -150),
    ]
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as bf:
        for qn, flg, st, nst, tl in records_spec:
            r = pysam.AlignedSegment(bf.header)
            r.query_name = qn
            r.query_sequence = s1[st : st + 50]
            r.flag = flg
            r.reference_id = 0
            r.reference_start = st
            r.mapping_quality = 60
            r.cigar = [(0, 50)]
            if nst >= 0:
                r.next_reference_id = 0
                r.next_reference_start = nst
            r.template_length = tl
            r.query_qualities = pysam.qualitystring_to_array("I" * 50)
            bf.write(r)

    bam_in = tmp_path / "edge.bam"
    subprocess.check_call(["samtools", "sort", "-o", str(bam_in), str(unsorted)], env=_tool_env())
    subprocess.check_call(["samtools", "index", str(bam_in)], env=_tool_env())

    # 1. Single-sample multi-pass
    m1 = tmp_path / "m1"
    m1.mkdir()
    run_make_remap_reads(
        bam_file=str(bam_in), variant_file=str(vcf_1s), samples=["S1"], out_dir=str(m1)
    )
    r1_1 = _fastq_records(m1 / "edge_swapped_alleles_r1.fq")
    r2_1 = _fastq_records(m1 / "edge_swapped_alleles_r2.fq")
    assert [h[:-2] for h, _, _ in r1_1] == [h[:-2] for h, _, _ in r2_1]
    parents_1 = {h.split("_WASP_")[0] for h, _, _ in r1_1}
    assert parents_1 == {"good_pair_1", "good_with_sec_supp"}

    # 2. Multi-sample multi-pass
    m2 = tmp_path / "m2"
    m2.mkdir()
    run_make_remap_reads(
        bam_file=str(bam_in), variant_file=str(vcf_2s), samples=["S1", "S2"], out_dir=str(m2)
    )
    r1_2 = _fastq_records(m2 / "edge_swapped_alleles_r1.fq")
    r2_2 = _fastq_records(m2 / "edge_swapped_alleles_r2.fq")
    assert [h[:-2] for h, _, _ in r1_2] == [h[:-2] for h, _, _ in r2_2]
    parents_2 = {h.split("_WASP_")[0] for h, _, _ in r1_2}
    assert parents_2 == {"good_pair_1", "good_with_sec_supp"}

    # 3. Unified single-pass pipeline (parallel & sequential)
    for use_par in (True, False):
        mu = tmp_path / f"mu_{use_par}"
        mu.mkdir()
        stats = run_make_remap_reads_unified(
            bam_file=str(bam_in),
            variant_file=str(vcf_1s),
            samples=["S1"],
            out_dir=str(mu),
            use_parallel=use_par,
            compress_output=False,
        )
        ru1 = _fastq_records(Path(stats["remap_fq1"]))
        ru2 = _fastq_records(Path(stats["remap_fq2"]))
        assert [h[:-2] for h, _, _ in ru1] == [h[:-2] for h, _, _ in ru2]
        for h, _, _ in ru1:
            assert not h.startswith("bad_dup_")
            assert not h.startswith("bad_singleton")
            assert not h.startswith("bad_orphan_")
            assert not h.startswith("bad_both_")
            assert not h.startswith("bad_neither_")
