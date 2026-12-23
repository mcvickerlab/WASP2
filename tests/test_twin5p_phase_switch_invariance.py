"""Regression tests proving Twin5p direct indel calls are invariant to neighbor phase switches.

Under Twin5p's default marginalized background policy (and default `focal-patch-v2` capture
supplement on paired FASTQs), inverting the phase (`0|1` <-> `1|0`) of neighboring heterozygous
variants in the same phase block must NOT flip direct indel calls, acceptance verdicts,
log-odds, or final counts — and fragments covering only neighboring phased SNVs must remain
uncalled at the focal indel in every phase configuration.
"""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
from pathlib import Path

import polars as pl
import pysam
import pytest
from typer.testing import CliRunner

from counting.__main__ import app as count_app
from mapping.__main__ import app as map_app
from wasp2.combinatorics_indels import rc_seq

runner = CliRunner()


def _det_seq(length: int, seed: int) -> str:
    x = seed ^ 0x9E3779B97F4A7C15
    bases = "ACGT"
    out: list[str] = []
    for _ in range(length):
        x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
        x ^= (x >> 7) & 0xFFFFFFFFFFFFFFFF
        x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
        out.append(bases[x & 3])
    return "".join(out)


def _alt_base(base: str) -> str:
    return {"A": "G", "G": "A", "C": "T", "T": "C"}.get(base.upper(), "A")


def _write_indexed_fasta(path: Path, contigs: dict[str, str]) -> None:
    with path.open("w", encoding="ascii") as wf:
        for name, seq in contigs.items():
            wf.write(f">{name}\n{seq}\n")
    pysam.faidx(str(path))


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


def _align_pairs_deterministic(
    fq1: Path,
    fq2: Path,
    chr1_seq: str,
    out_bam: Path,
) -> None:
    """Deterministic paired-end linear aligner for unit testing without external BWA."""
    header = pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": "chr1", "LN": len(chr1_seq)}],
        }
    )
    unsorted_bam = out_bam.with_suffix(".unsorted.bam")

    def _read_fq(path: Path) -> list[tuple[str, str, str]]:
        lines = path.read_text(encoding="ascii").splitlines()
        out: list[tuple[str, str, str]] = []
        for i in range(0, len(lines), 4):
            qn = lines[i][1:].split()[0]
            if qn.endswith(("/1", "/2")):
                qn = qn[:-2]
            out.append((qn, lines[i + 1], lines[i + 3]))
        return out

    def _place(seq: str, is_rev: bool) -> tuple[int, str]:
        target = rc_seq(seq) if is_rev else seq
        length = len(target)
        idx = chr1_seq.find(target)
        if idx >= 0:
            return idx, f"{length}M"
        seed_len = min(20, max(12, length // 4))
        idx_l = chr1_seq.find(target[:seed_len])
        if idx_l >= 0:
            if idx_l + length <= len(chr1_seq):
                mm = sum(a != b for a, b in zip(target, chr1_seq[idx_l : idx_l + length]))
                if mm <= 3:
                    return idx_l, f"{length}M"
            return idx_l, f"{seed_len}M{length - seed_len}S"
        idx_r = chr1_seq.find(target[-seed_len:])
        if idx_r >= 0:
            start = idx_r + seed_len - length
            if start >= 0 and start + length <= len(chr1_seq):
                mm = sum(a != b for a, b in zip(target, chr1_seq[start : start + length]))
                if mm <= 3:
                    return start, f"{length}M"
            return idx_r, f"{length - seed_len}S{seed_len}M"
        return 100, f"{length}M"

    recs1 = _read_fq(fq1)
    recs2 = _read_fq(fq2)
    with pysam.AlignmentFile(str(unsorted_bam), "wb", header=header) as wb:
        for (qn1, s1, q1), (qn2, s2, q2) in zip(recs1, recs2):
            assert qn1 == qn2
            p1, cig1 = _place(s1, is_rev=False)
            p2, cig2 = _place(s2, is_rev=True)

            a1 = pysam.AlignedSegment(header)
            a1.query_name = qn1
            a1.query_sequence = s1
            a1.flag = 0x1 | 0x2 | 0x20 | 0x40
            a1.reference_id = 0
            a1.reference_start = p1
            a1.mapping_quality = 60
            a1.cigarstring = cig1
            a1.query_qualities = pysam.qualitystring_to_array(q1)
            a1.next_reference_id = 0
            a1.next_reference_start = p2
            a1.template_length = (p2 + len(s2)) - p1

            a2 = pysam.AlignedSegment(header)
            a2.query_name = qn2
            a2.query_sequence = rc_seq(s2)
            a2.flag = 0x1 | 0x2 | 0x10 | 0x80
            a2.reference_id = 0
            a2.reference_start = p2
            a2.mapping_quality = 60
            a2.cigarstring = cig2
            a2.query_qualities = pysam.qualitystring_to_array(q2[::-1])
            a2.next_reference_id = 0
            a2.next_reference_start = p1
            a2.template_length = -a1.template_length

            wb.write(a1)
            wb.write(a2)

    pysam.sort("-o", str(out_bam), str(unsorted_bam))
    unsorted_bam.unlink(missing_ok=True)
    pysam.index(str(out_bam))


@pytest.mark.parametrize("indel_kind", ["insertion", "deletion"])
def test_twin5p_marginalized_direct_indel_calls_invariant_to_neighbor_phase_switch(
    tmp_path: Path,
    indel_kind: str,
) -> None:
    """Inverting neighboring het SNV phase (`0|1` <-> `1|0`) in the same phase set must produce
    zero flips in Twin5p direct indel calls, verdicts, log-odds, or counts under default settings.
    """
    chr1_ref = _det_seq(3600, seed=4201 if indel_kind == "insertion" else 4202)

    # Place 3 neighboring het SNVs in the same phase set PS=1 around focal indel at pos0=1800:
    # - far_up_p0 (1680): covered by neighbor-SNV-only fragments that do NOT span the focal indel
    # - near_up_p0 (1786): 14 bp upstream of focal indel (co-spanned with focal indel)
    # - near_dn_p0 (1822): downstream of focal indel (co-spanned with focal indel)
    far_up_p0 = 1680
    near_up_p0 = 1786
    focal_p0 = 1800
    near_dn_p0 = 1822

    far_up_ref, far_up_alt = chr1_ref[far_up_p0], _alt_base(chr1_ref[far_up_p0])
    near_up_ref, near_up_alt = chr1_ref[near_up_p0], _alt_base(chr1_ref[near_up_p0])
    near_dn_ref, near_dn_alt = chr1_ref[near_dn_p0], _alt_base(chr1_ref[near_dn_p0])

    if indel_kind == "insertion":
        focal_ref = chr1_ref[focal_p0]
        ins_seq = "GTACGTACGTAC"  # 12 bp insertion
        focal_alt = focal_ref + ins_seq
    else:
        focal_ref = chr1_ref[focal_p0 : focal_p0 + 11]  # 10 bp deletion
        focal_alt = chr1_ref[focal_p0]

    ref_fa = tmp_path / f"ref_{indel_kind}.fa"
    _write_indexed_fasta(ref_fa, {"chr1": chr1_ref})

    # Construct true biological haplotypes (hap_ref = all REF, hap_alt = all ALT in cis):
    win0 = 1500
    win1 = 2200
    hap_ref = chr1_ref[win0:win1]
    hap_alt_parts = list(chr1_ref[win0:win1])
    hap_alt_parts[far_up_p0 - win0] = far_up_alt
    hap_alt_parts[near_up_p0 - win0] = near_up_alt
    hap_alt_parts[near_dn_p0 - win0] = near_dn_alt
    rel_f = focal_p0 - win0
    hap_alt = (
        "".join(hap_alt_parts[:rel_f])
        + focal_alt
        + "".join(hap_alt_parts[rel_f + len(focal_ref) :])
    )

    pairs: list[tuple[str, str, str]] = []
    # 1) 4 enclosing REF fragments spanning near_up + focal + near_dn:
    for i in range(4):
        off = rel_f - 42 + i * 3
        pairs.append(
            (f"direct_ref_{i}", hap_ref[off : off + 100], rc_seq(hap_ref[off + 60 : off + 160]))
        )
    # 2) 4 enclosing ALT fragments spanning near_up + focal + near_dn:
    for i in range(4):
        off = rel_f - 42 + i * 3
        pairs.append(
            (f"direct_alt_{i}", hap_alt[off : off + 100], rc_seq(hap_alt[off + 60 : off + 160]))
        )
    # 3) For insertion: 2 insertion-interior (1B-only) ALT fragments starting inside the insertion:
    if indel_kind == "insertion":
        for i in range(2):
            off_in = rel_f + 3 + i
            pairs.append(
                (
                    f"interior_alt_{i}",
                    hap_alt[off_in : off_in + 100],
                    rc_seq(hap_alt[off_in + 50 : off_in + 150]),
                )
            )
    # 4) 2 neighbor-SNV-only fragments (1 REF, 1 ALT at far_up_p0=1680) that overlap the cluster
    #    capture flank or nearby SNV without spanning the focal indel:
    rel_far = far_up_p0 - win0
    pairs.append(
        (
            "neighbor_snv_only_ref",
            hap_ref[rel_far - 30 : rel_far + 70],
            rc_seq(hap_ref[rel_far - 10 : rel_far + 90]),
        )
    )
    pairs.append(
        (
            "neighbor_snv_only_alt",
            hap_alt[rel_far - 30 : rel_far + 70],
            rc_seq(hap_alt[rel_far - 10 : rel_far + 90]),
        )
    )

    fq1 = tmp_path / f"{indel_kind}_R1.fq"
    fq2 = tmp_path / f"{indel_kind}_R2.fq"
    _write_fastq_pairs(fq1, fq2, pairs)

    orig_bam = tmp_path / f"{indel_kind}_orig.bam"
    _align_pairs_deterministic(fq1, fq2, chr1_ref, orig_bam)

    phase_configs = {
        "cis_baseline": ("0|1", "0|1", "0|1", "0|1"),
        "all_neighbors_flipped": ("1|0", "1|0", "0|1", "1|0"),
        "single_neighbor_flipped": ("0|1", "1|0", "0|1", "0|1"),
        "focal_phase_flipped": ("0|1", "0|1", "1|0", "0|1"),
    }

    ledger_by_cfg: dict[str, dict[str, tuple[str, str, str, str, float]]] = {}
    counts_by_cfg: dict[str, tuple[int, int, int, int]] = {}

    for cfg_name, (gt_far, gt_up, gt_focal, gt_dn) in phase_configs.items():
        cfg_dir = tmp_path / f"{indel_kind}_{cfg_name}"
        cfg_dir.mkdir()
        vcf_path = cfg_dir / "donor.vcf"
        vcf_path.write_text(
            "##fileformat=VCFv4.2\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
            f"##contig=<ID=chr1,length={len(chr1_ref)}>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDONOR1\n"
            f"chr1\t{far_up_p0 + 1}\t.\t{far_up_ref}\t{far_up_alt}\t.\tPASS\t.\tGT:PS\t{gt_far}:1\n"
            f"chr1\t{near_up_p0 + 1}\t.\t{near_up_ref}\t{near_up_alt}\t.\tPASS\t.\tGT:PS\t{gt_up}:1\n"
            f"chr1\t{focal_p0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT:PS\t{gt_focal}:1\n"
            f"chr1\t{near_dn_p0 + 1}\t.\t{near_dn_ref}\t{near_dn_alt}\t.\tPASS\t.\tGT:PS\t{gt_dn}:1\n",
            encoding="utf-8",
        )

        # Use ALL defaults (twin5p + marginalized + focal-patch-v2):
        out_dir = cfg_dir / "wasp_out"
        res_mk = runner.invoke(
            map_app,
            [
                "make-reads",
                str(orig_bam),
                str(vcf_path),
                "--samples",
                "DONOR1",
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

        bundle_json = out_dir / f"{orig_bam.stem}_wasp_data_files.json"
        bundle = json.loads(bundle_json.read_text(encoding="utf-8"))
        assert bundle["indel_constructor"] == "twin5p"
        assert bundle["indel_background_policy"] == "marginalized"
        assert bundle["indel_capture_supplement"] == "focal-patch-v2"

        rem_bam = cfg_dir / "remapped.bam"
        _align_pairs_deterministic(
            Path(bundle["remap_fq1"]),
            Path(bundle["remap_fq2"]),
            chr1_ref,
            rem_bam,
        )

        filt_bam = out_dir / "filt.bam"
        res_fl = runner.invoke(
            map_app,
            ["filter-remapped", str(rem_bam), "--json", str(bundle_json), "-o", str(filt_bam)],
        )
        assert res_fl.exit_code == 0, res_fl.output

        cnt_tsv = out_dir / "counts.tsv"
        res_cn = runner.invoke(
            count_app,
            [
                "count-variants",
                str(filt_bam),
                str(vcf_path),
                "--samples",
                "DONOR1",
                "--variants",
                "indel",
                "--reference",
                str(ref_fa),
                "-o",
                str(cnt_tsv),
            ],
        )
        assert res_cn.exit_code == 0, res_cn.output

        df_main = pl.read_csv(cnt_tsv, separator="\t")
        df_side = pl.read_csv(out_dir / "counts.indel_combinatorics_counts.tsv", separator="\t")
        assert df_main.height == 1
        counts_by_cfg[cfg_name] = (
            int(df_main["ref_count"][0]),
            int(df_main["alt_count"][0]),
            int(df_side["ref_count_1a"][0]),
            int(df_side["alt_count_1a"][0]),
        )

        ledger: dict[str, tuple[str, str, str, str, float]] = {}
        with (out_dir / "filt.indel_fragments.tsv").open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                ledger[row["qname"]] = (
                    row["accepted_1b"],
                    row["accepted_1a"],
                    row["call"],
                    row["reason"],
                    float(row["log_odds_alt_vs_ref"]),
                )
        ledger_by_cfg[cfg_name] = ledger

        # Neighbor-SNV-only fragments must never be directly called at the focal indel:
        for nb_qn in ("neighbor_snv_only_ref", "neighbor_snv_only_alt"):
            if nb_qn in ledger:
                assert ledger[nb_qn][0] == "false"
                assert ledger[nb_qn][2] == "UNRESOLVED"

    expected_alt_1b = 6 if indel_kind == "insertion" else 4
    expected_counts = (4, expected_alt_1b, 4, 4)
    baseline_ledger = ledger_by_cfg["cis_baseline"]
    assert counts_by_cfg["cis_baseline"] == expected_counts

    for cfg_name, cfg_counts in counts_by_cfg.items():
        assert cfg_counts == expected_counts, (
            f"Count mismatch under {cfg_name}: {cfg_counts} != {expected_counts}"
        )
        cfg_ledger = ledger_by_cfg[cfg_name]
        assert set(cfg_ledger.keys()) == set(baseline_ledger.keys())
        for qn, base_v in baseline_ledger.items():
            cur_v = cfg_ledger[qn]
            assert cur_v[:4] == base_v[:4], (
                f"Direct call flipped for {qn} under {cfg_name}: {cur_v[:4]} != {base_v[:4]}"
            )
            assert cur_v[4] == pytest.approx(base_v[4], abs=1e-4)


def test_twin5p_default_focal_patch_v2_rescued_reads_phase_switch_invariant(tmp_path: Path) -> None:
    """S0-missed dense-SNP ALT reads rescued by the promoted default `focal-patch-v2` supplement
    must remain 100% invariant when flanking cis-SNV phases flip (`0|1` <-> `1|0`).
    """
    bwa_exe = shutil.which("bwa")
    if bwa_exe is None:
        pytest.skip("bwa binary not available on PATH")

    chr1 = _det_seq(4000, seed=8181)
    focal_p0 = 2000
    focal_ref = chr1[focal_p0]
    ins_16 = "GTACGTACGTACGTAC"
    focal_alt = focal_ref + ins_16

    snp1_p0 = 1990
    snp1_ref, snp1_alt = chr1[snp1_p0], _alt_base(chr1[snp1_p0])
    snp2_p0 = 2012
    snp2_ref, snp2_alt = chr1[snp2_p0], _alt_base(chr1[snp2_p0])

    ref_fa = tmp_path / "bwa_ref.fa"
    _write_indexed_fasta(ref_fa, {"chr1": chr1})
    subprocess.run(
        [bwa_exe, "index", str(ref_fa)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
    )

    # 54-bp ALT read with both cis-SNPs + 16-bp insertion (unmapped in S0 linear BWA, rescued by default focal-patch-v2)
    # plus a 100-bp enclosing REF read pair:
    hap_list = list(chr1[focal_p0 - 17 : focal_p0 + 21])
    hap_list[snp1_p0 - (focal_p0 - 17)] = snp1_alt
    hap_list[snp2_p0 - (focal_p0 - 17)] = snp2_alt
    alt_54 = "".join(hap_list[:18]) + ins_16 + "".join(hap_list[18:])
    assert len(alt_54) == 54

    fq1 = tmp_path / "R1.fq"
    fq2 = tmp_path / "R2.fq"
    _write_fastq_pairs(
        fq1,
        fq2,
        [
            ("rescued_alt_54", alt_54, rc_seq(alt_54)),
            (
                "enclosing_ref_100",
                chr1[focal_p0 - 45 : focal_p0 + 55],
                rc_seq(chr1[focal_p0 - 20 : focal_p0 + 80]),
            ),
        ],
        qual_char="?",
    )

    s0_sam = tmp_path / "s0.sam"
    s0_bam = tmp_path / "s0.bam"
    with s0_sam.open("wb") as ws:
        subprocess.run(
            [bwa_exe, "mem", "-M", "-I", "60,15,100,25", str(ref_fa), str(fq1), str(fq2)],
            stdout=ws,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(s0_bam), str(s0_sam))
    pysam.index(str(s0_bam))

    results_by_phase: dict[str, tuple[tuple[int, int], dict[str, tuple[str, str, float]]]] = {}
    for label, (gt1, gtf, gt2) in (
        ("cis", ("0|1", "0|1", "0|1")),
        ("neighbors_switched", ("1|0", "0|1", "1|0")),
    ):
        run_dir = tmp_path / label
        run_dir.mkdir()
        vcf_p = run_dir / "donor.vcf"
        vcf_p.write_text(
            "##fileformat=VCFv4.2\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
            f"##contig=<ID=chr1,length={len(chr1)}>\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
            f"chr1\t{snp1_p0 + 1}\t.\t{snp1_ref}\t{snp1_alt}\t.\tPASS\t.\tGT:PS\t{gt1}:1\n"
            f"chr1\t{focal_p0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT:PS\t{gtf}:1\n"
            f"chr1\t{snp2_p0 + 1}\t.\t{snp2_ref}\t{snp2_alt}\t.\tPASS\t.\tGT:PS\t{gt2}:1\n",
            encoding="utf-8",
        )
        out_dir = run_dir / "out"
        r_mk = runner.invoke(
            map_app,
            [
                "make-reads",
                str(s0_bam),
                str(vcf_p),
                "--samples",
                "SAMPLE1",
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
        assert r_mk.exit_code == 0, r_mk.output
        b_json = out_dir / "s0_wasp_data_files.json"
        b_meta = json.loads(b_json.read_text(encoding="utf-8"))
        assert b_meta["indel_capture_supplement"] == "focal-patch-v2"

        rem_sam = out_dir / "rem.sam"
        rem_bam = out_dir / "rem.bam"
        with rem_sam.open("wb") as wr_s:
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
                    b_meta["remap_fq1"],
                    b_meta["remap_fq2"],
                ],
                stdout=wr_s,
                stderr=subprocess.DEVNULL,
                check=True,
            )
        pysam.sort("-o", str(rem_bam), str(rem_sam))
        pysam.index(str(rem_bam))

        filt_bam = out_dir / "filt.bam"
        r_fl = runner.invoke(
            map_app,
            ["filter-remapped", str(rem_bam), "--json", str(b_json), "-o", str(filt_bam)],
        )
        assert r_fl.exit_code == 0, r_fl.output

        cnt_tsv = out_dir / "counts.tsv"
        r_cn = runner.invoke(
            count_app,
            [
                "count-variants",
                str(filt_bam),
                str(vcf_p),
                "--samples",
                "SAMPLE1",
                "--variants",
                "indel",
                "--reference",
                str(ref_fa),
                "-o",
                str(cnt_tsv),
            ],
        )
        assert r_cn.exit_code == 0, r_cn.output

        df = pl.read_csv(cnt_tsv, separator="\t")
        verdicts: dict[str, tuple[str, str, float]] = {}
        with (out_dir / "filt.indel_fragments.tsv").open("r", encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                verdicts[row["qname"]] = (
                    row["accepted_1b"],
                    row["call"],
                    float(row["log_odds_alt_vs_ref"]),
                )
        results_by_phase[label] = ((int(df["ref_count"][0]), int(df["alt_count"][0])), verdicts)

    assert results_by_phase["cis"][0] == (1, 1)
    assert results_by_phase["neighbors_switched"][0] == (1, 1)
    assert set(results_by_phase["cis"][1].keys()) == {"rescued_alt_54", "enclosing_ref_100"}
    assert set(results_by_phase["neighbors_switched"][1].keys()) == {
        "rescued_alt_54",
        "enclosing_ref_100",
    }
    for qn in ("rescued_alt_54", "enclosing_ref_100"):
        c_v = results_by_phase["cis"][1][qn]
        s_v = results_by_phase["neighbors_switched"][1][qn]
        assert c_v[:2] == s_v[:2]
        assert c_v[2] == pytest.approx(s_v[2], abs=1e-4)
