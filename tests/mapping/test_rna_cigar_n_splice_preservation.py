"""Regression tests for RNA CIGAR 'N' skipped-intron SNV preservation (Commit A3)
and Figure 1E split non-overlap / overlap retention telemetry.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import pysam
import pytest

from mapping.run_mapping import run_make_remap_reads, run_make_remap_reads_unified, run_wasp_filt


def _tool_env() -> dict[str, str]:
    env = os.environ.copy()
    return env


def _have_tools() -> bool:
    env_path = _tool_env()["PATH"]
    return all(shutil.which(t, path=env_path) is not None for t in ("samtools", "bgzip", "tabix"))


def _det_seq(length: int, seed: int) -> str:
    bases = "ACGT"
    state = seed & 0xFFFFFFFF
    out = []
    for _ in range(length):
        state = (1664525 * state + 1013904223) & 0xFFFFFFFF
        out.append(bases[(state >> 16) & 3])
    return "".join(out)


def _parse_cigar(cigar_str: str) -> list[tuple[int, int]]:
    op_map = {"M": 0, "I": 1, "D": 2, "N": 3, "S": 4, "H": 5, "=": 7, "X": 8}
    tuples = []
    num = ""
    for ch in cigar_str:
        if ch.isdigit():
            num += ch
        else:
            tuples.append((op_map[ch], int(num)))
            num = ""
    return tuples


def _extract_spliced_seq(ref_seq: str, start0: int, tuples: list[tuple[int, int]]) -> str:
    cur = start0
    chunks = []
    for op, length in tuples:
        if op in {0, 7, 8}:
            chunks.append(ref_seq[cur : cur + length])
            cur += length
        elif op in {2, 3}:
            cur += length
        elif op in {1, 4}:
            chunks.append("A" * length)
    return "".join(chunks)


def _write_vcf_gz(
    vcf_gz: Path,
    contigs: list[tuple[str, int]],
    rows: list[tuple],
    samples: list[str] | None = None,
) -> None:
    if samples is None:
        samples = ["HG00731"]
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


def _fastq_parent_qnames(fq_path: Path) -> set[str]:
    if not fq_path.exists() or fq_path.stat().st_size == 0:
        return set()
    parents = set()
    with open(fq_path, encoding="utf-8") as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            _s = fh.readline()
            _p = fh.readline()
            _q = fh.readline()
            tok = h.strip().lstrip("@").split()[0]
            if tok.endswith("/1") or tok.endswith("/2"):
                tok = tok[:-2]
            parents.add(tok.split("_WASP_")[0])
    return parents


# Exact 5 ERR1050079.* read geometries from HG00731 10,000-pair RNA splice audit (rebased to local coords)
ERR1050079_SPECS = [
    # (qname, r1_flag, r1_start0, r1_cigar, r2_flag, r2_start0, r2_cigar, intronic_snv_pos0_list)
    ("ERR1050079.1004", 83, 1118, "3M9806N48M", 163, 999, "51M", [4508]),
    ("ERR1050079.1007", 99, 999, "51M", 147, 1621, "4M228N47M", [1692]),
    (
        "ERR1050079.1017",
        99,
        999,
        "51M",
        147,
        1108,
        "46M2178N5M",
        [1577, 1624, 2110, 2111, 2127, 2682, 2883],
    ),
    ("ERR1050079.1053", 99, 999, "37M309N14M", 147, 3353, "51M", [1134]),
    ("ERR1050079.1061", 99, 999, "20M2910N31M", 147, 4638, "31M114N20M", [1262]),
]


@pytest.mark.skipif(not _have_tools(), reason="Requires samtools, bgzip, and tabix")
def test_cigar_n_intronic_snvs_stay_in_keep_bam_and_mixed_pairs_swap_exonic_snvs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """1. All 5 ERR1050079.* intron-only CIGAR-N pairs must remain in keep.bam (not discarded!).
    2. Mixed pairs (intronic SNV inside CIGAR-N + aligned-exon SNV) must swap ONLY the exonic SNV.
    3. Downstream spliced exons (Read 1 @ 1000: 25M5000N26M) must NOT advance SortedQuerent past
       a subsequent coordinate-sorted Read 2 @ 1050: 51M overlapping an SNV at 1075!
    4. wasp_data_files.json must record exact split Figure 1E pair accounting.
    """
    monkeypatch.setenv("PATH", _tool_env()["PATH"])
    clen = 25000
    chroms = [(f"chr_err{i + 1}", clen) for i in range(len(ERR1050079_SPECS))] + [
        ("chr_mixed_and_order", clen)
    ]
    seqs = {c: _det_seq(ln, seed=8300 + i) for i, (c, ln) in enumerate(chroms)}
    tid_map = {c: i for i, (c, _) in enumerate(chroms)}

    vcf_rows_1s = []
    vcf_rows_2s = []
    pair_specs = []

    for idx, (qn, f1, s1, c1, f2, s2, c2, snvs0) in enumerate(ERR1050079_SPECS):
        cname = f"chr_err{idx + 1}"
        for p0 in snvs0:
            rb = seqs[cname][p0]
            ab = {"A": "G", "G": "A", "C": "T", "T": "C"}[rb]
            vcf_rows_1s.append((cname, p0 + 1, rb, ab, "0|1"))
            vcf_rows_2s.append((cname, p0 + 1, rb, ab, "0|1", "1|0"))
        pair_specs.append((qn, cname, f1, s1, c1, f2, s2, c2))

    cm = "chr_mixed_and_order"
    # Mixed Pair 1 & 2: spliced R1 (25M 5000N 26M) at 1000 -> Exon1 [1000..1025), Intron [1025..6025), Exon2 [6025..6051)
    # Intronic SNV at 3500 (inside 5000N) + Exonic SNV at 6035 (inside Exon2)!
    # PLUS SortedQuerent cursor-order stress Read 2 ("ORDER_STRESS_EXONIC") at 1050 (51M) overlapping SNV at 1075 (< 6025!!)!
    for p0 in [3500, 6035, 1075, 9020]:
        rb = seqs[cm][p0]
        ab = {"A": "G", "G": "A", "C": "T", "T": "C"}[rb]
        vcf_rows_1s.append((cm, p0 + 1, rb, ab, "0|1"))
        vcf_rows_2s.append((cm, p0 + 1, rb, ab, "0|1", "1|0"))

    pair_specs.extend(
        [
            # Mixed pair (starts at 1000, exon 2 reaches 6051)
            ("MIXED_PAIR_1", cm, 99, 1000, "25M5000N26M", 147, 6200, "51M"),
            # Subsequent read starting at 1050 (< 6025!) overlapping SNV at 1075
            ("ORDER_STRESS_EXONIC", cm, 99, 1050, "51M", 147, 1300, "51M"),
            # Pure exonic SNV at 9020
            ("PURE_EXONIC_1", cm, 99, 9000, "51M", 147, 9200, "51M"),
            # Non-variant spliced pair
            ("NONVAR_SPLICED_1", cm, 99, 12000, "25M400N26M", 147, 12600, "51M"),
        ]
    )

    vcf_1s = tmp_path / "rna1.vcf.gz"
    _write_vcf_gz(
        vcf_1s,
        chroms,
        sorted(set(vcf_rows_1s), key=lambda x: (x[0], x[1])),
        samples=["HG00731"],
    )
    vcf_2s = tmp_path / "rna2.vcf.gz"
    _write_vcf_gz(
        vcf_2s,
        chroms,
        sorted(set(vcf_rows_2s), key=lambda x: (x[0], x[1])),
        samples=["HG00731", "HG00732"],
    )

    unsorted = tmp_path / "rna.unsorted.bam"
    hdr = {"HD": {"VN": "1.6"}, "SQ": [{"SN": c, "LN": ln} for c, ln in chroms]}
    with pysam.AlignmentFile(str(unsorted), "wb", header=hdr) as bf:
        for qn, cname, f1, s1, c1, f2, s2, c2 in pair_specs:
            tid = tid_map[cname]
            rseq = seqs[cname]
            for flg, st0, cstr, nst0 in [(f1, s1, c1, s2), (f2, s2, c2, s1)]:
                ctup = _parse_cigar(cstr)
                qseq = _extract_spliced_seq(rseq, st0, ctup)
                r = pysam.AlignedSegment(bf.header)
                r.query_name = qn
                r.query_sequence = qseq
                r.flag = flg
                r.reference_id = tid
                r.reference_start = st0
                r.mapping_quality = 255
                r.cigar = ctup
                r.next_reference_id = tid
                r.next_reference_start = nst0
                r.template_length = (nst0 - st0) if nst0 >= st0 else -(st0 - nst0)
                r.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
                bf.write(r)

    bam_in = tmp_path / "rna.bam"
    subprocess.check_call(["samtools", "sort", "-o", str(bam_in), str(unsorted)], env=_tool_env())
    subprocess.check_call(["samtools", "index", str(bam_in)], env=_tool_env())

    # 1. Single-sample multi-pass + full filter-remapped telemetry
    m1 = tmp_path / "m1"
    m1.mkdir()
    wjson = tmp_path / "wasp1.json"
    run_make_remap_reads(
        bam_file=str(bam_in),
        variant_file=str(vcf_1s),
        samples=["HG00731"],
        out_dir=str(m1),
        out_json=str(wjson),
    )
    meta = json.loads(wjson.read_text(encoding="utf-8"))
    with pysam.AlignmentFile(meta["keep_bam"], "rb") as kf:
        keep_qnames = {r.query_name for r in kf.fetch(until_eof=True)}
    with pysam.AlignmentFile(meta["to_remap_bam"], "rb") as tf:
        toremap_qnames = {r.query_name for r in tf.fetch(until_eof=True)}
    fq_parents = _fastq_parent_qnames(Path(meta["remap_fq1"]))

    expected_keep = {spec[0] for spec in ERR1050079_SPECS} | {"NONVAR_SPLICED_1"}
    expected_remap = {"MIXED_PAIR_1", "ORDER_STRESS_EXONIC", "PURE_EXONIC_1"}
    assert keep_qnames == expected_keep
    assert toremap_qnames == expected_remap
    assert fq_parents == expected_remap
    assert meta["nonoverlap_kept_pairs"] == 6
    assert meta["overlap_candidate_pairs"] == 3
    assert meta["remap_emitted_parent_pairs"] == 3

    # Simulate STAR remapping where 2 of the 3 overlap candidates remap back to same coords and 1 shifts
    remap_unsorted = tmp_path / "remapped.unsorted.bam"
    with (
        pysam.AlignmentFile(meta["to_remap_bam"], "rb") as tf,
        pysam.AlignmentFile(str(remap_unsorted), "wb", header=tf.header) as rf,
    ):
        orig_by_q: dict[str, list[pysam.AlignedSegment]] = {}
        for rec in tf.fetch(until_eof=True):
            orig_by_q.setdefault(rec.query_name, []).append(rec)
        for qn, recs in orig_by_q.items():
            r1 = next(r for r in recs if r.is_read1)
            r2 = next(r for r in recs if r.is_read2)
            wname = f"{qn}_WASP_{r1.reference_start}_{r2.reference_start}_1_1"
            shift = 250 if qn == "PURE_EXONIC_1" else 0
            for src, mate_src in [(r1, r2), (r2, r1)]:
                nr = pysam.AlignedSegment(rf.header)
                nr.query_name = wname
                nr.query_sequence = src.query_sequence
                nr.flag = src.flag
                nr.reference_id = src.reference_id
                nr.reference_start = src.reference_start + shift
                nr.mapping_quality = 255
                nr.cigar = src.cigar
                nr.next_reference_id = mate_src.reference_id
                nr.next_reference_start = mate_src.reference_start + shift
                nr.template_length = src.template_length
                nr.query_qualities = src.query_qualities
                rf.write(nr)
    remap_bam = tmp_path / "remapped.bam"
    subprocess.check_call(
        ["samtools", "sort", "-o", str(remap_bam), str(remap_unsorted)], env=_tool_env()
    )
    subprocess.check_call(["samtools", "index", str(remap_bam)], env=_tool_env())

    final_bam = tmp_path / "final.bam"
    run_wasp_filt(
        remapped_bam=str(remap_bam), wasp_data_json=str(wjson), wasp_out_bam=str(final_bam)
    )
    post_meta = json.loads(wjson.read_text(encoding="utf-8"))
    assert post_meta["nonoverlap_kept_pairs"] == 6
    assert post_meta["overlap_candidate_pairs"] == 3
    assert post_meta["overlap_retained_pairs"] == 2
    assert post_meta["overlap_rejected_pairs"] == 1
    assert post_meta["total_retained_pairs"] == 8

    # 2. Multi-sample multi-pass
    m2 = tmp_path / "m2"
    m2.mkdir()
    run_make_remap_reads(
        bam_file=str(bam_in),
        variant_file=str(vcf_2s),
        samples=["HG00731", "HG00732"],
        out_dir=str(m2),
    )
    assert _fastq_parent_qnames(m2 / "rna_swapped_alleles_r1.fq") == expected_remap

    # 3. Unified single-pass pipeline (parallel & sequential)
    for use_par in (True, False):
        mu = tmp_path / f"mu_{use_par}"
        mu.mkdir()
        ustats = run_make_remap_reads_unified(
            bam_file=str(bam_in),
            variant_file=str(vcf_1s),
            samples=["HG00731"],
            out_dir=str(mu),
            use_parallel=use_par,
            compress_output=False,
        )
        assert ustats["pairs_kept"] == 6
        assert ustats["pairs_with_variants"] == 3
        assert ustats["pairs_skipped_unmappable"] == 0
        assert _fastq_parent_qnames(Path(ustats["remap_fq1"])) == expected_remap
