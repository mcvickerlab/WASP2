"""Unit and real-BWA end-to-end tests for `wasp2.indel_capture_supplement` (`local-indel-patch-v1`)."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pysam

import wasp2_rust
from wasp2.combinatorics_indels import rc_seq
from wasp2.indel_capture_supplement import (
    build_symmetric_focal_patch_fasta,
    is_lossless_clean_offtarget_proper_pair,
    resolve_bwa_binary,
    supplement_uncaptured_memory_pairs,
)


def _det_seq(length: int, seed: int) -> str:
    x = seed ^ 0x9E3779B97F4A7C15
    bases = "ACGT"
    out = []
    for _ in range(length):
        x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
        x ^= (x >> 7) & 0xFFFFFFFFFFFFFFFF
        x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
        out.append(bases[x & 3])
    return "".join(out)


def _write_and_bwa_index_fasta(fa_path: Path, contigs: dict[str, str], bwa_exe: Path) -> None:
    with fa_path.open("w", encoding="ascii") as wf:
        for cname, seq in contigs.items():
            wf.write(f">{cname}\n")
            for i in range(0, len(seq), 80):
                wf.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(fa_path))
    subprocess.run(
        [str(bwa_exe), "index", str(fa_path)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
    )


def test_patch_fasta_symmetry_and_phase_state_invariance(tmp_path: Path) -> None:
    """Patch FASTA must be 100% identical across `0|1`, `1|0`, phase-switched cis-SNPs, and `0/1` unphased VCFs."""
    chr1 = _det_seq(3000, seed=101)
    ref_fa = tmp_path / "ref.fa"
    with ref_fa.open("w", encoding="ascii") as wf:
        wf.write(f">chr1\n{chr1}\n")
    pysam.faidx(str(ref_fa))

    focal_p0 = 1400
    focal_ref = chr1[focal_p0]
    focal_alt = focal_ref + "ACTGACTGACTGACTG"
    snp_p0 = 1360
    snp_ref = chr1[snp_p0]
    snp_alt = "C" if snp_ref != "C" else "T"

    win_lo0, win_hi0 = 800, 2000
    raw_win = chr1[win_lo0:win_hi0]

    clusters_variants = [
        # 1) Phased 0|1 cis:
        [
            (
                snp_p0,
                [snp_ref, snp_alt],
                0,
                1,
                1,
                False,
                False,
                f"chr1:{snp_p0 + 1}:{snp_ref}:{snp_alt}",
            ),
            (
                focal_p0,
                [focal_ref, focal_alt],
                0,
                1,
                1,
                True,
                False,
                f"chr1:{focal_p0 + 1}:{focal_ref}:{focal_alt}",
            ),
        ],
        # 2) Flipped 1|0 focal & switched SNP:
        [
            (
                snp_p0,
                [snp_ref, snp_alt],
                0,
                1,
                1,
                False,
                False,
                f"chr1:{snp_p0 + 1}:{snp_ref}:{snp_alt}",
            ),
            (
                focal_p0,
                [focal_ref, focal_alt],
                1,
                0,
                1,
                True,
                False,
                f"chr1:{focal_p0 + 1}:{focal_ref}:{focal_alt}",
            ),
        ],
        # 3) Unphased 0/1 (`ps_opt = None`):
        [
            (
                snp_p0,
                [snp_ref, snp_alt],
                0,
                1,
                None,
                False,
                False,
                f"chr1:{snp_p0 + 1}:{snp_ref}:{snp_alt}",
            ),
            (
                focal_p0,
                [focal_ref, focal_alt],
                0,
                1,
                None,
                True,
                False,
                f"chr1:{focal_p0 + 1}:{focal_ref}:{focal_alt}",
            ),
        ],
    ]

    fasta_texts = []
    for idx, sites in enumerate(clusters_variants):
        cl = {
            "cluster_id": f"cl_{idx}",
            "chrom": "chr1",
            "window_start0": win_lo0,
            "full_reference": raw_win,
            "sites": sites,
        }
        out_fa = tmp_path / f"patch_{idx}.fa"
        spec = build_symmetric_focal_patch_fasta(
            [cl], ref_fa, out_fa, flank_bp=300, build_index=False
        )
        assert spec.contig_count == 2
        fasta_texts.append(out_fa.read_text(encoding="ascii"))

    assert fasta_texts[0] == fasta_texts[1] == fasta_texts[2]
    # Verify neighbor SNP ALT was NOT injected into either patch contig:
    with pysam.FastaFile(str(tmp_path / "patch_0.fa")) as pfa:
        r_seq = pfa.fetch("wasp2_patch|0|0|REF")
        a_seq = pfa.fetch("wasp2_patch|0|0|ALT")
        assert len(a_seq) - len(r_seq) == 16


def test_short_54bp_16bp_insertion_rescue_and_paralog_fail_closed_with_real_bwa(
    tmp_path: Path,
) -> None:
    """Real `bwa mem` test:
    1) A `54 bp` `16 bp`-insertion ALT pair with `k_max = 18 < 19 bp` is completely unmapped (`0x4`)
       in default linear `bwa mem`, rescued by `local-indel-patch-v1`, and accepted as `ALT` (`0` errors)
       by the unchanged `wasp2_rust` caller (`twin5p` & `shared-footprint`).
    2) A planted off-target paralog read pair on `chr2_paralog` that matches `patch_ALT` locally
       retains its `S0` `chr2_paralog` alignment in `decoy_windows` and fails closed (`0` false calls).
    3) Already-captured `S0` pairs produce bit-identical verdicts and log-odds.
    """
    bwa_exe = resolve_bwa_binary()
    chr1 = _det_seq(4000, seed=2026)
    focal_p0 = 2000
    focal_ref = chr1[focal_p0]
    ins_16 = "GTACGTACGTACGTAC"
    focal_alt = focal_ref + ins_16

    # Plant a realistic segmental paralog on `chr2_paralog` around pos 1400 that shares the 16 bp insertion
    # and flanking sequence with 2 paralog-divergent bases inside `[-14, +15]` (`offset 26` and `offset 68` of `alt_core`),
    # so `paralog_decoy_90` still aligns to `patch_ALT` locally while `alt_short_54` has >= 2 distinguishing bases vs `chr2_paralog`:
    chr2_base = _det_seq(3500, seed=9091)
    alt_core = chr1[focal_p0 - 40 : focal_p0 + 1] + ins_16 + chr1[focal_p0 + 1 : focal_p0 + 45]
    paralog_core_list = list(alt_core)
    paralog_core_list[28] = "A" if paralog_core_list[28] != "A" else "G"
    paralog_core_list[66] = "T" if paralog_core_list[66] != "T" else "C"
    paralog_core = "".join(paralog_core_list)
    chr2 = chr2_base[:1400] + paralog_core + chr2_base[1400 + len(paralog_core) :]

    ref_fa = tmp_path / "genome.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1, "chr2_paralog": chr2}, bwa_exe)

    win_lo0, win_hi0 = 1200, 2800
    lid = f"chr1:{focal_p0 + 1}:{focal_ref}:{focal_alt}"
    cluster = {
        "cluster_id": "cl_0",
        "chrom": "chr1",
        "window_start0": win_lo0,
        "full_reference": chr1[win_lo0:win_hi0],
        "sites": [(focal_p0, [focal_ref, focal_alt], 0, 1, 1, True, False, lid)],
    }

    # Pair 1 (`alt_short_54`): 54 bp physical template on `chr1` ALT:
    # 18 bp left of insertion (`chr1[focal_p0 - 17 : focal_p0 + 1]`) + 16 bp `ins_16` + 20 bp right (`chr1[focal_p0 + 1 : focal_p0 + 21]`),
    # with 1 sequencing error at right-flank offset 10 -> max exact `GRCh38` match is 18 bp (`< 19 bp` BWA `-k 19` seed)!
    hap_alt_54 = list(
        chr1[focal_p0 - 17 : focal_p0 + 1] + ins_16 + chr1[focal_p0 + 1 : focal_p0 + 21]
    )
    assert len(hap_alt_54) == 54
    # Introduce 1 base error 10 bp into the 20 bp right flank so right flank splits into 9 bp + 10 bp (< 19 bp) on `chr1`,
    # while on `patch_ALT` it still has a `18 + 16 + 9 = 43 bp` contiguous exact seed!
    err_idx = 18 + 16 + 9
    hap_alt_54[err_idx] = "A" if hap_alt_54[err_idx] != "A" else "G"
    alt_54_r1 = "".join(hap_alt_54)
    alt_54_r2 = rc_seq(alt_54_r1)

    # Pair 2 (`ref_captured_100`): standard 100 bp REF pair already captured in S0:
    ref_100_r1 = chr1[focal_p0 - 45 : focal_p0 + 55]
    ref_100_r2 = rc_seq(chr1[focal_p0 - 20 : focal_p0 + 80])

    # Pair 3 (`paralog_decoy_90`): 90 bp pair originating from `chr2_paralog` (`1400 .. 1490`):
    par_r1 = chr2[1400:1490]
    par_r2 = rc_seq(chr2[1405:1495])

    # Run linear GRCh38 S0 `bwa mem -a -M`:
    s0_r1 = tmp_path / "s0_R1.fq"
    s0_r2 = tmp_path / "s0_R2.fq"
    test_pairs = [
        ("alt_short_54", alt_54_r1, [30] * len(alt_54_r1), alt_54_r2, [30] * len(alt_54_r2)),
        (
            "ref_captured_100",
            ref_100_r1,
            [30] * len(ref_100_r1),
            ref_100_r2,
            [30] * len(ref_100_r2),
        ),
        ("paralog_decoy_90", par_r1, [30] * len(par_r1), par_r2, [30] * len(par_r2)),
    ]
    with s0_r1.open("w", encoding="ascii") as f1, s0_r2.open("w", encoding="ascii") as f2:
        for qn, s1, q1, s2, q2 in test_pairs:
            f1.write(f"@{qn}\n{s1}\n+\n{''.join(chr(q + 33) for q in q1)}\n")
            f2.write(f"@{qn}\n{s2}\n+\n{''.join(chr(q + 33) for q in q2)}\n")

    s0_sam = subprocess.check_output(
        [
            str(bwa_exe),
            "mem",
            "-a",
            "-M",
            "-I",
            "75,20,130,30",
            str(ref_fa),
            str(s0_r1),
            str(s0_r2),
        ],
        stderr=subprocess.DEVNULL,
        text=True,
    )

    s0_captured: set[str] = set()
    s0_offtarget_decoys: dict[str, list[str]] = {qn: [] for qn, *_ in test_pairs}
    for ln in s0_sam.splitlines():
        if not ln or ln[0] == "@":
            continue
        cols = ln.split("\t")
        qn, flag = cols[0], int(cols[1])
        if flag & 0x4:
            continue
        ch, p0 = cols[2], int(cols[3]) - 1
        if ch == "chr1" and abs(p0 - focal_p0) <= 500:
            s0_captured.add(qn)
        elif ch == "chr2_paralog":
            w = chr2[max(0, p0 - 120) : min(len(chr2), p0 + 220)]
            if w not in s0_offtarget_decoys[qn]:
                s0_offtarget_decoys[qn].append(w)

    # Verify linear `S0` completely missed `alt_short_54` (`k_max < 19`!) and captured `ref_captured_100`:
    assert "alt_short_54" not in s0_captured
    assert "ref_captured_100" in s0_captured
    assert "paralog_decoy_90" not in s0_captured
    assert len(s0_offtarget_decoys["paralog_decoy_90"]) >= 1

    # Now run `local-indel-patch-v1` on the uncaptured pairs (`alt_short_54` and `paralog_decoy_90`):
    patch_spec = build_symmetric_focal_patch_fasta(
        [cluster], ref_fa, tmp_path / "focal_patch.fa", flank_bp=400, bwa_bin=bwa_exe
    )
    uncap_pairs = [p for p in test_pairs if p[0] not in s0_captured]
    sup_res = supplement_uncaptured_memory_pairs(
        patch_spec, uncap_pairs, threads=2, bwa_I="75,20,130,30", bwa_bin=bwa_exe
    )
    assert sup_res.rescued_qname_to_cluster.get("alt_short_54") == 0
    # Even if `paralog_decoy_90` ALSO matches `patch_ALT` and enters candidate evaluation:
    candidate_ids = sorted(s0_captured | set(sup_res.rescued_qname_to_cluster.keys()))
    assert "alt_short_54" in candidate_ids

    by_qn = {p[0]: p for p in test_pairs}
    for ctor in ("twin5p", "shared-footprint"):
        prep_in = [
            {
                "qname": qn,
                "cluster_index": 0,
                "r1_seq": by_qn[qn][1],
                "r1_qual": by_qn[qn][2],
                "r2_seq": by_qn[qn][3],
                "r2_qual": by_qn[qn][4],
                "cycle_len": max(len(by_qn[qn][1]), len(by_qn[qn][3])),
            }
            for qn in candidate_ids
        ]
        q_batch = wasp2_rust.prepare_combinatorics_queries_batch_py(
            [cluster], prep_in, constructor=ctor, insert_qual=20, num_threads=2
        )
        # Align counterfactual queries against FULL `genome.fa` (`chr1` + `chr2_paralog`):
        cf_r1 = tmp_path / f"cf_{ctor}_R1.fq"
        cf_r2 = tmp_path / f"cf_{ctor}_R2.fq"
        with cf_r1.open("w", encoding="ascii") as w1, cf_r2.open("w", encoding="ascii") as w2:
            for row in q_batch:
                qn = row["qname"]
                for qi, (r1s, r1q, r2s, r2q) in enumerate(row["queries"]):
                    w1.write(f"@{qn}__{qi}\n{r1s}\n+\n{''.join(chr(q + 33) for q in r1q)}\n")
                    w2.write(f"@{qn}__{qi}\n{r2s}\n+\n{''.join(chr(q + 33) for q in r2q)}\n")
        cf_sam = subprocess.check_output(
            [
                str(bwa_exe),
                "mem",
                "-a",
                "-M",
                "-I",
                "75,20,130,30",
                str(ref_fa),
                str(cf_r1),
                str(cf_r2),
            ],
            stderr=subprocess.DEVNULL,
            text=True,
        )
        cf_decoys: dict[str, list[str]] = {
            qn: list(s0_offtarget_decoys[qn]) for qn in candidate_ids
        }
        for ln in cf_sam.splitlines():
            if not ln or ln[0] == "@":
                continue
            cols = ln.split("\t")
            qn_orig = cols[0].split("__")[0]
            flag = int(cols[1])
            if flag & 0x4:
                continue
            ch, p0 = cols[2], int(cols[3]) - 1
            if ch == "chr2_paralog":
                w = chr2[max(0, p0 - 120) : min(len(chr2), p0 + 220)]
                if w not in cf_decoys[qn_orig]:
                    cf_decoys[qn_orig].append(w)

        eval_in = [
            {
                **p_item,
                "decoy_windows": cf_decoys[p_item["qname"]],
                "mapper_search_incomplete": False,
            }
            for p_item in prep_in
        ]
        ev_rows = {
            r["qname"]: r["verdicts"][0]
            for r in wasp2_rust.evaluate_combinatorics_remap_batch_py(
                [cluster],
                eval_in,
                constructor=ctor,
                background_policy="marginalized",
                insert_qual=20,
                num_threads=2,
            )
        }
        # 1) `alt_short_54` is rescued and accepted as `"ALT"`:
        assert ev_rows["alt_short_54"]["accepted_1b"] is True
        assert ev_rows["alt_short_54"]["call"] == "ALT"
        # 2) `ref_captured_100` is accepted as `"REF"` and bit-identical to baseline without supplement:
        assert ev_rows["ref_captured_100"]["accepted_1b"] is True
        assert ev_rows["ref_captured_100"]["call"] == "REF"
        base_only = wasp2_rust.evaluate_combinatorics_remap_batch_py(
            [cluster],
            [x for x in eval_in if x["qname"] == "ref_captured_100"],
            constructor=ctor,
            background_policy="marginalized",
            insert_qual=20,
            num_threads=1,
        )[0]["verdicts"][0]
        assert (
            ev_rows["ref_captured_100"]["log_odds_alt_vs_ref"] == base_only["log_odds_alt_vs_ref"]
        )
        # 3) `paralog_decoy_90` MUST fail closed (`accepted_1b == False`, `observed_decoy_competition`):
        if "paralog_decoy_90" in ev_rows:
            assert ev_rows["paralog_decoy_90"]["accepted_1b"] is False
            assert ev_rows["paralog_decoy_90"]["reason"] == "observed_decoy_competition"


def test_long_320bp_fragment_geometry_and_lossless_skip_helper(tmp_path: Path) -> None:
    """Verify `DEFAULT_PATCH_FLANK_BP = 1050` captures 320 bp physical fragments and lossless skip predicate holds."""
    bwa_exe = resolve_bwa_binary()
    chr1 = _det_seq(4000, seed=5150)
    focal_p0 = 2000
    focal_ref = chr1[focal_p0]
    ins_18 = "CATGCATGCATGCATGCA"
    focal_alt = focal_ref + ins_18
    ref_fa = tmp_path / "ref_long.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1}, bwa_exe)

    cluster = {
        "cluster_id": "cl_long",
        "chrom": "chr1",
        "window_start0": 800,
        "full_reference": chr1[800:3200],
        "sites": [
            (
                focal_p0,
                [focal_ref, focal_alt],
                0,
                1,
                1,
                True,
                False,
                f"chr1:{focal_p0 + 1}:{focal_ref}:{focal_alt}",
            )
        ],
    }
    patch_spec = build_symmetric_focal_patch_fasta(
        [cluster], ref_fa, tmp_path / "patch_long.fa", bwa_bin=bwa_exe
    )

    # 320 bp physical ALT fragment: Mate 1 (50 bp) spans 18 bp insertion (`16 + 18 + 16 = 50 bp`, `k_max = 16 < 19`),
    # Mate 2 (50 bp) sits 270..320 bp downstream:
    alt_hap = chr1[focal_p0 - 15 : focal_p0 + 1] + ins_18 + chr1[focal_p0 + 1 : focal_p0 + 350]
    m1 = alt_hap[:50]
    m2 = rc_seq(alt_hap[270:320])
    sup = supplement_uncaptured_memory_pairs(
        patch_spec,
        [("long_frag_320", m1, [30] * 50, m2, [30] * 50)],
        bwa_I="320,25,400,200",
        bwa_bin=bwa_exe,
    )
    assert sup.rescued_qname_to_cluster == {"long_frag_320": 0}

    assert (
        is_lossless_clean_offtarget_proper_pair(
            [(False, True, 60, False, True, 1), (False, True, 60, False, True, 2)]
        )
        is True
    )
    assert (
        is_lossless_clean_offtarget_proper_pair(
            [(False, True, 0, False, True, 1), (False, True, 60, False, True, 2)]
        )
        is False
    )
    assert (
        is_lossless_clean_offtarget_proper_pair(
            [(False, True, 60, True, False, 1), (False, True, 60, False, True, 2)]
        )
        is False
    )


def test_exact_segmental_duplication_zero_divergence_fails_closed(tmp_path: Path) -> None:
    """If an off-target locus is 100% base-identical across the entire rescued ALT read span,
    the unchanged caller MUST reject the rescued read (`observed_decoy_competition`, `0` false calls).
    """
    bwa_exe = resolve_bwa_binary()
    chr1 = _det_seq(4000, seed=777)
    focal_p0 = 2000
    focal_ref = chr1[focal_p0]
    ins_16 = "GTACGTACGTACGTAC"
    focal_alt = focal_ref + ins_16

    chr2_base = _det_seq(3500, seed=888)
    exact_dup = chr1[focal_p0 - 40 : focal_p0 + 1] + ins_16 + chr1[focal_p0 + 1 : focal_p0 + 45]
    chr2 = chr2_base[:1400] + exact_dup + chr2_base[1400 + len(exact_dup) :]

    ref_fa = tmp_path / "dup_genome.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1, "chr2_dup": chr2}, bwa_exe)

    lid = f"chr1:{focal_p0 + 1}:{focal_ref}:{focal_alt}"
    cluster = {
        "cluster_id": "cl_dup",
        "chrom": "chr1",
        "window_start0": 1200,
        "full_reference": chr1[1200:2800],
        "sites": [(focal_p0, [focal_ref, focal_alt], 0, 1, 1, True, False, lid)],
    }
    hap_54 = chr1[focal_p0 - 17 : focal_p0 + 1] + ins_16 + chr1[focal_p0 + 1 : focal_p0 + 21]
    r1_s, r2_s = hap_54, rc_seq(hap_54)

    patch_spec = build_symmetric_focal_patch_fasta(
        [cluster], ref_fa, tmp_path / "p_dup.fa", bwa_bin=bwa_exe
    )
    sup = supplement_uncaptured_memory_pairs(
        patch_spec,
        [("dup_54", r1_s, [30] * 54, r2_s, [30] * 54)],
        bwa_I="54,10,80,30",
        bwa_bin=bwa_exe,
    )
    assert sup.rescued_qname_to_cluster == {"dup_54": 0}

    # In S0 / remap on `dup_genome.fa`, `dup_54` maps with 0 mismatches to `chr2_dup`:
    ev_rows = wasp2_rust.evaluate_combinatorics_remap_batch_py(
        [cluster],
        [
            {
                "qname": "dup_54",
                "cluster_index": 0,
                "r1_seq": r1_s,
                "r1_qual": [30] * 54,
                "r2_seq": r2_s,
                "r2_qual": [30] * 54,
                "cycle_len": 54,
                "decoy_windows": [chr2[1300:1600]],
                "mapper_search_incomplete": False,
            }
        ],
        constructor="twin5p",
        background_policy="marginalized",
        insert_qual=20,
        num_threads=1,
    )
    v0 = ev_rows[0]["verdicts"][0]
    assert v0["accepted_1b"] is False
    assert v0["reason"] == "observed_decoy_competition"


def test_cli_focal_patch_supplement_end_to_end_real_bwa(tmp_path: Path) -> None:
    """Full `wasp2-map make-reads` -> `bwa mem` -> `filter-remapped` -> `wasp2-count count-variants`
    integration test comparing `--indel-capture-supplement none` vs `--indel-capture-supplement focal-patch`.
    """
    import polars as pl
    from typer.testing import CliRunner

    from counting.__main__ import app as count_app
    from mapping.__main__ import app as map_app

    runner = CliRunner()
    bwa_exe = resolve_bwa_binary()

    chr1 = _det_seq(4000, seed=4242)
    focal_p0 = 2000
    focal_ref = chr1[focal_p0]
    ins_16 = "GTACGTACGTACGTAC"
    focal_alt = focal_ref + ins_16

    chr2_base = _det_seq(3500, seed=9191)
    alt_core = chr1[focal_p0 - 40 : focal_p0 + 1] + ins_16 + chr1[focal_p0 + 1 : focal_p0 + 45]
    par_list = list(alt_core)
    par_list[28] = "A" if par_list[28] != "A" else "G"
    par_list[66] = "T" if par_list[66] != "T" else "C"
    chr2 = chr2_base[:1400] + "".join(par_list) + chr2_base[1400 + len(par_list) :]

    ref_fa = tmp_path / "cli_genome.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1, "chr2_paralog": chr2}, bwa_exe)

    vcf_path = tmp_path / "donor.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        "##contig=<ID=chr1,length=4000>\n"
        "##contig=<ID=chr2_paralog,length=3500>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
        f"chr1\t{focal_p0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n",
        encoding="utf-8",
    )

    # 1) `alt_54`: 54 bp insertion ALT pair with 1 error in right flank -> unmapped in linear S0 BWA:
    hap_54 = list(chr1[focal_p0 - 17 : focal_p0 + 1] + ins_16 + chr1[focal_p0 + 1 : focal_p0 + 21])
    hap_54[18 + 16 + 9] = "A" if hap_54[18 + 16 + 9] != "A" else "G"
    alt_54_r1 = "".join(hap_54)
    alt_54_r2 = rc_seq(alt_54_r1)

    # 2) `ref_100`: 100 bp REF pair captured in S0:
    ref_100_r1 = chr1[focal_p0 - 45 : focal_p0 + 55]
    ref_100_r2 = rc_seq(chr1[focal_p0 - 20 : focal_p0 + 80])

    # 3) `par_90`: true off-target paralog read pair from `chr2_paralog` (mapped with 1 mismatch so it gets queried):
    par_r1_list = list(chr2[1400:1490])
    par_r1_list[5] = "A" if par_r1_list[5] != "A" else "G"
    par_r1 = "".join(par_r1_list)
    par_r2 = rc_seq(chr2[1405:1495])

    fq1 = tmp_path / "raw_R1.fq"
    fq2 = tmp_path / "raw_R2.fq"
    with fq1.open("w", encoding="ascii") as w1, fq2.open("w", encoding="ascii") as w2:
        for qn, r1s, r2s in (
            ("alt_54", alt_54_r1, alt_54_r2),
            ("ref_100", ref_100_r1, ref_100_r2),
            ("par_90", par_r1, par_r2),
        ):
            w1.write(f"@{qn}\n{r1s}\n+\n{'?' * len(r1s)}\n")
            w2.write(f"@{qn}\n{r2s}\n+\n{'?' * len(r2s)}\n")

    s0_sam = tmp_path / "s0.sam"
    s0_bam = tmp_path / "s0.bam"
    with s0_sam.open("wb") as ws:
        subprocess.run(
            [str(bwa_exe), "mem", "-M", "-I", "75,20,130,30", str(ref_fa), str(fq1), str(fq2)],
            stdout=ws,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(s0_bam), str(s0_sam))
    pysam.index(str(s0_bam))

    counts_by_mode = {}
    for supp_mode in ("none", "focal-patch"):
        odir = tmp_path / f"cli_{supp_mode}"
        r_mk = runner.invoke(
            map_app,
            [
                "make-reads",
                str(s0_bam),
                str(vcf_path),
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
                "--indel-capture-supplement",
                supp_mode,
                "--bwa-bin",
                str(bwa_exe),
                "-o",
                str(odir),
            ],
        )
        assert r_mk.exit_code == 0, r_mk.output
        b_json = odir / "s0_wasp_data_files.json"
        b_doc = json.loads(b_json.read_text(encoding="utf-8"))
        rem_sam = odir / "remap.sam"
        rem_bam = odir / "remap.bam"
        with rem_sam.open("wb") as wr_s:
            subprocess.run(
                [
                    str(bwa_exe),
                    "mem",
                    "-a",
                    "-M",
                    "-I",
                    "75,20,130,30",
                    str(ref_fa),
                    b_doc["remap_fq1"],
                    b_doc["remap_fq2"],
                ],
                stdout=wr_s,
                stderr=subprocess.DEVNULL,
                check=True,
            )
        pysam.sort("-o", str(rem_bam), str(rem_sam))
        pysam.index(str(rem_bam))

        filt_bam = odir / "s0_wasp_filt.bam"
        r_fl = runner.invoke(
            map_app,
            ["filter-remapped", str(rem_bam), "--json", str(b_json), "-o", str(filt_bam)],
        )
        assert r_fl.exit_code == 0, r_fl.output

        # Verify zero duplicate primary QNAMEs per mate in `filt_bam` AND `par_90` preserved on `chr2_paralog`:
        prim_qname_mates = []
        par_chrs = set()
        with pysam.AlignmentFile(str(filt_bam), "rb") as bf:
            for rec in bf.fetch(until_eof=True):
                if rec.is_secondary or rec.is_supplementary or rec.is_unmapped:
                    continue
                prim_qname_mates.append((rec.query_name, 1 if rec.is_read1 else 2))
                if rec.query_name == "par_90":
                    par_chrs.add(rec.reference_name)
        assert len(prim_qname_mates) == len(set(prim_qname_mates))
        assert par_chrs == {"chr2_paralog"}

        cnt_tsv = odir / "counts.tsv"
        r_cn = runner.invoke(
            count_app,
            [
                "count-variants",
                str(filt_bam),
                str(vcf_path),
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
        counts_by_mode[supp_mode] = (int(df["ref_count"][0]), int(df["alt_count"][0]))

    # Without supplement, `alt_54` was unmapped in S0 (`1 REF, 0 ALT`);
    # with `focal-patch`, `alt_54` is rescued (`1 REF, 1 ALT`) while `par_90` fails closed (`0` false calls)!
    assert counts_by_mode["none"] == (1, 0)
    assert counts_by_mode["focal-patch"] == (1, 1)


def test_cli_inverted_strand_offtarget_paralog_fails_closed(tmp_path: Path) -> None:
    """Verify an inverted-strand (`-`) off-target paralog read rescued by `--indel-capture-supplement focal-patch`
    is rejected by bidirectional (`+`/`-`) decoy window scoring in `filter-remapped`.
    """
    import polars as pl
    from typer.testing import CliRunner

    from counting.__main__ import app as count_app
    from mapping.__main__ import app as map_app

    runner = CliRunner()
    bwa_exe = resolve_bwa_binary()

    chr1 = _det_seq(4000, seed=9090)
    focal_p0 = 2000
    focal_ref = chr1[focal_p0]
    ins_14 = "TACGTACGTACGTA"
    focal_alt = focal_ref + ins_14
    alt_span_74 = chr1[focal_p0 - 29 : focal_p0 + 1] + ins_14 + chr1[focal_p0 + 1 : focal_p0 + 31]

    # Plant the EXACT reverse-complement of `alt_span_74` (with 1 mismatch vs ALT so `NM=1` if mutated,
    # or exact on chr2_inv so chr2_inv is an inverted paralog!) on `chr2_inv`:
    inv_par = list(rc_seq(alt_span_74))
    chr2_base = _det_seq(3600, seed=9191)
    chr2 = chr2_base[:1500] + "".join(inv_par) + chr2_base[1500 + len(inv_par) :]

    ref_fa = tmp_path / "inv_ref.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1, "chr2_inv": chr2}, bwa_exe)

    vcf_path = tmp_path / "inv.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr1,length={len(chr1)}>\n"
        f"##contig=<ID=chr2_inv,length={len(chr2)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
        f"chr1\t{focal_p0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )

    # Synthesize a read pair from `chr2_inv` with 1 sequencing error (`NM == 1`, so NOT skipped by lossless NM==0 filter!):
    frag_inv = list(chr2[1500 : 1500 + len(inv_par)])
    frag_inv[10] = "A" if frag_inv[10] != "A" else "G"
    s_r1 = "".join(frag_inv)
    s_r2 = rc_seq(s_r1)

    fq1, fq2 = tmp_path / "inv_R1.fq", tmp_path / "inv_R2.fq"
    q_str = "?" * len(s_r1)
    fq1.write_text(f"@inv_par_read\n{s_r1}\n+\n{q_str}\n", encoding="ascii")
    fq2.write_text(f"@inv_par_read\n{s_r2}\n+\n{q_str}\n", encoding="ascii")

    s0_sam = tmp_path / "s0.sam"
    s0_bam = tmp_path / "s0.bam"
    with s0_sam.open("wb") as ws:
        subprocess.run(
            [str(bwa_exe), "mem", "-M", "-I", "75,15,120,30", str(ref_fa), str(fq1), str(fq2)],
            stdout=ws,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(s0_bam), str(s0_sam))
    pysam.index(str(s0_bam))

    odir = tmp_path / "out_inv"
    r_mk = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_path),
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
            "--indel-capture-supplement",
            "focal-patch",
            "--bwa-bin",
            str(bwa_exe),
            "-o",
            str(odir),
        ],
    )
    assert r_mk.exit_code == 0, r_mk.output
    b_json = odir / "s0_wasp_data_files.json"
    b_doc = json.loads(b_json.read_text(encoding="utf-8"))
    rem_sam = odir / "rem.sam"
    rem_bam = odir / "rem.bam"
    with rem_sam.open("wb") as wr_s:
        subprocess.run(
            [
                str(bwa_exe),
                "mem",
                "-M",
                "-I",
                "75,15,120,30",
                str(ref_fa),
                b_doc["remap_fq1"],
                b_doc["remap_fq2"],
            ],
            stdout=wr_s,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(rem_bam), str(rem_sam))
    pysam.index(str(rem_bam))

    filt_bam = odir / "filt.bam"
    r_fl = runner.invoke(
        map_app,
        ["filter-remapped", str(rem_bam), "--json", str(b_json), "-o", str(filt_bam)],
    )
    assert r_fl.exit_code == 0, r_fl.output

    cnt_tsv = odir / "cnt.tsv"
    r_cn = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_path),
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
    assert (int(df["ref_count"][0]), int(df["alt_count"][0])) == (0, 0)


def test_cli_long_insert_620bp_offtarget_paralog_fails_closed(tmp_path: Path) -> None:
    """Adversarial regression [HIGH-1]: A 2x80bp off-target paralog read pair with 620 bp outer
    span (460 bp inner gap > 360 bp) and 1 mismatch (NM=1) must have its two mates merged onto
    a single spanning decoy window and fail closed with 0 false acceptances."""
    import polars as pl
    from typer.testing import CliRunner

    from counting.__main__ import app as count_app
    from mapping.__main__ import app as map_app

    bwa_exe = resolve_bwa_binary()
    runner = CliRunner()

    chr1 = _det_seq(4200, seed=7101)
    focal_p0 = 2000
    focal_ref = chr1[focal_p0]
    ins_14 = "TACGTACGTACGTA"
    focal_alt = focal_ref + ins_14
    # Build the 620 bp ALT template on chr1 `[focal_p0 - 30 .. focal_p0 + 576)` (+14 bp ins = 620 bp):
    alt_template_620 = (
        chr1[focal_p0 - 30 : focal_p0 + 1] + ins_14 + chr1[focal_p0 + 1 : focal_p0 + 576]
    )
    assert len(alt_template_620) == 620

    # Plant this exact 620 bp paralog on `chr2_long`:
    chr2_base = _det_seq(4200, seed=7102)
    chr2 = chr2_base[:1500] + alt_template_620 + chr2_base[1500 + 620 :]

    ref_fa = tmp_path / "long_par.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1, "chr2_long": chr2}, bwa_exe)

    vcf_path = tmp_path / "long_par.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr1,length={len(chr1)}>\n"
        f"##contig=<ID=chr2_long,length={len(chr2)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
        f"chr1\t{focal_p0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )

    # 2x80bp read pair from `chr2_long` (outer span 620 bp -> inner gap 460 bp!) with 1 base error on R1 (NM=1):
    r1_list = list(alt_template_620[:80])
    r1_list[8] = "C" if r1_list[8] != "C" else "T"
    s_r1 = "".join(r1_list)
    s_r2 = rc_seq(alt_template_620[-80:])

    fq1, fq2 = tmp_path / "lp_R1.fq", tmp_path / "lp_R2.fq"
    q80 = "?" * 80
    fq1.write_text(f"@long_par_620\n{s_r1}\n+\n{q80}\n", encoding="ascii")
    fq2.write_text(f"@long_par_620\n{s_r2}\n+\n{q80}\n", encoding="ascii")

    s0_sam = tmp_path / "s0.sam"
    s0_bam = tmp_path / "s0.bam"
    with s0_sam.open("wb") as ws:
        subprocess.run(
            [str(bwa_exe), "mem", "-M", "-I", "620,60,800,400", str(ref_fa), str(fq1), str(fq2)],
            stdout=ws,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(s0_bam), str(s0_sam))
    pysam.index(str(s0_bam))

    odir = tmp_path / "out_lp"
    r_mk = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_path),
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
            "--indel-capture-supplement",
            "focal-patch",
            "--bwa-bin",
            str(bwa_exe),
            "-o",
            str(odir),
        ],
    )
    assert r_mk.exit_code == 0, r_mk.output
    b_json = odir / "s0_wasp_data_files.json"
    b_doc = json.loads(b_json.read_text(encoding="utf-8"))
    rem_sam = odir / "rem.sam"
    rem_bam = odir / "rem.bam"
    with rem_sam.open("wb") as wr_s:
        subprocess.run(
            [
                str(bwa_exe),
                "mem",
                "-a",
                "-M",
                "-I",
                "620,60,800,400",
                str(ref_fa),
                b_doc["remap_fq1"],
                b_doc["remap_fq2"],
            ],
            stdout=wr_s,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(rem_bam), str(rem_sam))
    pysam.index(str(rem_bam))

    filt_bam = odir / "filt.bam"
    r_fl = runner.invoke(
        map_app,
        ["filter-remapped", str(rem_bam), "--json", str(b_json), "-o", str(filt_bam)],
    )
    assert r_fl.exit_code == 0, r_fl.output

    cnt_tsv = odir / "cnt.tsv"
    r_cn = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_path),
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
    assert (int(df["ref_count"][0]), int(df["alt_count"][0])) == (0, 0)


def test_cli_same_chrom_950bp_tandem_paralog_annulus_fails_closed(tmp_path: Path) -> None:
    """Adversarial regression [MEDIUM-2]: A tandem paralog on the SAME chromosome 950 bp
    downstream of `focal_pos0` (inside the former 800..1200 bp annulus) must be retained as
    an off-target decoy without self-overlapping `focal_pos0`, rejecting paralog reads (0, 0)."""
    import polars as pl
    from typer.testing import CliRunner

    from counting.__main__ import app as count_app
    from mapping.__main__ import app as map_app

    bwa_exe = resolve_bwa_binary()
    runner = CliRunner()

    chr1_base = _det_seq(5000, seed=7201)
    focal_p0 = 1500
    focal_ref = chr1_base[focal_p0]
    ins_14 = "CGTACGTACGTACG"
    focal_alt = focal_ref + ins_14
    alt_seg_84 = (
        chr1_base[focal_p0 - 34 : focal_p0 + 1] + ins_14 + chr1_base[focal_p0 + 1 : focal_p0 + 36]
    )
    # Plant tandem paralog on `chr1` at `focal_p0 + 950 = 2450` (outside window_end0 = 2301, < 1200 bp!):
    tandem_p0 = focal_p0 + 950
    chr1 = chr1_base[:tandem_p0] + alt_seg_84 + chr1_base[tandem_p0 + len(alt_seg_84) :]

    ref_fa = tmp_path / "tandem.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1}, bwa_exe)

    vcf_path = tmp_path / "tandem.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr1,length={len(chr1)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
        f"chr1\t{focal_p0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )

    frag_t = list(alt_seg_84[:80])
    frag_t[6] = "A" if frag_t[6] != "A" else "G"
    s_r1 = "".join(frag_t)
    s_r2 = rc_seq("".join(list(alt_seg_84[-80:])))
    q80 = "?" * 80
    fq1, fq2 = tmp_path / "td_R1.fq", tmp_path / "td_R2.fq"
    fq1.write_text(f"@tandem_950\n{s_r1}\n+\n{q80}\n", encoding="ascii")
    fq2.write_text(f"@tandem_950\n{s_r2}\n+\n{q80}\n", encoding="ascii")

    s0_sam = tmp_path / "s0.sam"
    s0_bam = tmp_path / "s0.bam"
    with s0_sam.open("wb") as ws:
        subprocess.run(
            [str(bwa_exe), "mem", "-M", "-I", "84,15,140,30", str(ref_fa), str(fq1), str(fq2)],
            stdout=ws,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(s0_bam), str(s0_sam))
    pysam.index(str(s0_bam))

    odir = tmp_path / "out_td"
    r_mk = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_path),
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
            "--indel-capture-supplement",
            "focal-patch",
            "--bwa-bin",
            str(bwa_exe),
            "-o",
            str(odir),
        ],
    )
    assert r_mk.exit_code == 0, r_mk.output
    b_json = odir / "s0_wasp_data_files.json"
    b_doc = json.loads(b_json.read_text(encoding="utf-8"))
    rem_sam = odir / "rem.sam"
    rem_bam = odir / "rem.bam"
    with rem_sam.open("wb") as wr_s:
        subprocess.run(
            [
                str(bwa_exe),
                "mem",
                "-a",
                "-M",
                "-I",
                "84,15,140,30",
                str(ref_fa),
                b_doc["remap_fq1"],
                b_doc["remap_fq2"],
            ],
            stdout=wr_s,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(rem_bam), str(rem_sam))
    pysam.index(str(rem_bam))

    filt_bam = odir / "filt.bam"
    r_fl = runner.invoke(
        map_app, ["filter-remapped", str(rem_bam), "--json", str(b_json), "-o", str(filt_bam)]
    )
    assert r_fl.exit_code == 0, r_fl.output

    cnt_tsv = odir / "cnt.tsv"
    r_cn = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_path),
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
    assert (int(df["ref_count"][0]), int(df["alt_count"][0])) == (0, 0)


def test_cli_contig_end_boundary_supplement_valid_bam(tmp_path: Path) -> None:
    """Adversarial regression [HIGH-2]: A rescued ALT insertion read within `len(seq)` bp of
    `contig_len` must have `reference_end <= contig_len` (no `CIGAR_MAPS_OFF_REFERENCE`) and
    cleanly index via `pysam.index`."""
    from typer.testing import CliRunner

    from mapping.__main__ import app as map_app

    bwa_exe = resolve_bwa_binary()
    runner = CliRunner()

    chr1 = _det_seq(1200, seed=7301)
    # Indel is 50 bp before the 3' end of chr1 (`1150` on a `1200 bp` contig!):
    focal_p0 = 1150
    focal_ref = chr1[focal_p0]
    ins_18 = "GTACGTACGTACGTACGT"
    focal_alt = focal_ref + ins_18
    # Plant a decoy for the flanking sequence on `chr2_dec` so linear GRCh38 `S0` displaces the ALT read off-target:
    chr2 = _det_seq(2000, seed=7302)
    chr2 = chr2[:800] + chr1[1080:1150] + chr2[870:]

    ref_fa = tmp_path / "end_ref.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1, "chr2_dec": chr2}, bwa_exe)

    vcf_path = tmp_path / "end.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID=chr1,length={len(chr1)}>\n"
        f"##contig=<ID=chr2_dec,length={len(chr2)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
        f"chr1\t{focal_p0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT\t0|1\n",
        encoding="utf-8",
    )

    # 2x75bp pair whose R2 ends right at `contig_len` on `patch_ALT` (`1218` on ALT -> `> 1200 - 75`!):
    alt_chr1 = chr1[: focal_p0 + 1] + ins_18 + chr1[focal_p0 + 1 :]
    assert len(alt_chr1) == 1218
    s_r1 = alt_chr1[1040:1115]
    s_r2 = rc_seq(alt_chr1[1143:1218])
    q75 = "?" * 75
    fq1, fq2 = tmp_path / "end_R1.fq", tmp_path / "end_R2.fq"
    fq1.write_text(f"@end_alt_read\n{s_r1}\n+\n{q75}\n", encoding="ascii")
    fq2.write_text(f"@end_alt_read\n{s_r2}\n+\n{q75}\n", encoding="ascii")

    # Pre-filtered empty S0 BAM (simulates S0 capture miss near contig boundary):
    empty_sam = tmp_path / "empty.sam"
    empty_bam = tmp_path / "empty.bam"
    empty_sam.write_text(
        f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{len(chr1)}\n@SQ\tSN:chr2_dec\tLN:{len(chr2)}\n",
        encoding="ascii",
    )
    pysam.sort("-o", str(empty_bam), str(empty_sam))
    pysam.index(str(empty_bam))

    odir = tmp_path / "out_end"
    r_mk = runner.invoke(
        map_app,
        [
            "make-reads",
            str(empty_bam),
            str(vcf_path),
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
            "--indel-capture-supplement",
            "focal-patch",
            "--bwa-bin",
            str(bwa_exe),
            "-o",
            str(odir),
        ],
    )
    assert r_mk.exit_code == 0, r_mk.output
    b_json = odir / "empty_wasp_data_files.json"
    b_doc = json.loads(b_json.read_text(encoding="utf-8"))
    rem_sam = odir / "rem.sam"
    rem_bam = odir / "rem.bam"
    with rem_sam.open("wb") as wr_s:
        subprocess.run(
            [
                str(bwa_exe),
                "mem",
                "-a",
                "-M",
                "-I",
                "175,20,250,100",
                str(ref_fa),
                b_doc["remap_fq1"],
                b_doc["remap_fq2"],
            ],
            stdout=wr_s,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(rem_bam), str(rem_sam))
    pysam.index(str(rem_bam))

    filt_bam = odir / "filt.bam"
    r_fl = runner.invoke(
        map_app, ["filter-remapped", str(rem_bam), "--json", str(b_json), "-o", str(filt_bam)]
    )
    assert r_fl.exit_code == 0, r_fl.output

    with pysam.AlignmentFile(str(filt_bam), "rb") as bf:
        recs = list(bf.fetch("chr1"))
        assert len(recs) == 2
        for rec in recs:
            assert 0 <= rec.reference_start < len(chr1)
            assert rec.reference_end is not None and rec.reference_end <= len(chr1)
            assert 0 <= rec.next_reference_start < len(chr1)
            assert rec.get_tag("WA") == "ALT"


def test_cli_focal_patch_v2_csr_and_emit_haplotype_inferred_opt_in(tmp_path: Path) -> None:
    """Verify `--indel-capture-supplement` defaults to `focal-patch-v2` on paired FASTQs,
    `--indel-capture-supplement none` explicitly disables rescue, `focal-patch-v2`
    rescues S0-missed dense-SNP ALT reads via the Rust CSR syncmer/Myers matcher without external patch BWA,
    and `--emit-haplotype-inferred` writes separate sidecar columns without altering primary `counts.tsv`.
    """
    import polars as pl
    from typer.testing import CliRunner

    from counting.__main__ import app as count_app
    from mapping.__main__ import app as map_app

    runner = CliRunner()
    bwa_exe = resolve_bwa_binary()
    chr1 = _det_seq(4000, seed=8080)
    focal_p0 = 2000
    focal_ref = chr1[focal_p0]
    ins_16 = "GTACGTACGTACGTAC"
    focal_alt = focal_ref + ins_16

    snp1_p0 = 1990
    snp1_ref = chr1[snp1_p0]
    snp1_alt = "C" if snp1_ref != "C" else "T"
    snp2_p0 = 2012
    snp2_ref = chr1[snp2_p0]
    snp2_alt = "G" if snp2_ref != "G" else "A"

    ref_fa = tmp_path / "v2_ref.fa"
    _write_and_bwa_index_fasta(ref_fa, {"chr1": chr1}, bwa_exe)

    vcf_path = tmp_path / "v2.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        '##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n'
        f"##contig=<ID=chr1,length={len(chr1)}>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
        f"chr1\t{snp1_p0 + 1}\t.\t{snp1_ref}\t{snp1_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n"
        f"chr1\t{focal_p0 + 1}\t.\t{focal_ref}\t{focal_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n"
        f"chr1\t{snp2_p0 + 1}\t.\t{snp2_ref}\t{snp2_alt}\t.\tPASS\t.\tGT:PS\t0|1:1\n",
        encoding="utf-8",
    )

    # Build 54-bp ALT read carrying BOTH cis-SNP ALT alleles + 16-bp insertion (unmapped in S0 linear BWA):
    hap_list = list(chr1[focal_p0 - 17 : focal_p0 + 21])
    hap_list[snp1_p0 - (focal_p0 - 17)] = snp1_alt
    hap_list[snp2_p0 - (focal_p0 - 17)] = snp2_alt
    rel_f = 17
    alt_54 = "".join(hap_list[: rel_f + 1]) + ins_16 + "".join(hap_list[rel_f + 1 :])
    assert len(alt_54) == 54
    r1_s, r2_s = alt_54, rc_seq(alt_54)

    fq1, fq2 = tmp_path / "v2_R1.fq", tmp_path / "v2_R2.fq"
    fq1.write_text(f"@v2_alt_54\n{r1_s}\n+\n{'?' * 54}\n", encoding="ascii")
    fq2.write_text(f"@v2_alt_54\n{r2_s}\n+\n{'?' * 54}\n", encoding="ascii")

    s0_sam = tmp_path / "s0.sam"
    s0_bam = tmp_path / "s0.bam"
    with s0_sam.open("wb") as ws:
        subprocess.run(
            [str(bwa_exe), "mem", "-M", "-I", "60,15,100,25", str(ref_fa), str(fq1), str(fq2)],
            stdout=ws,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(s0_bam), str(s0_sam))
    pysam.index(str(s0_bam))

    # Default (`--indel-capture-supplement` omitted -> `focal-patch-v2`):
    odir_def = tmp_path / "def_v2"
    r_def = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_path),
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
            str(odir_def),
        ],
    )
    assert r_def.exit_code == 0, r_def.output
    b_def = json.loads((odir_def / "s0_wasp_data_files.json").read_text(encoding="utf-8"))
    assert b_def["indel_capture_supplement"] == "focal-patch-v2"
    assert b_def["step1_dispositions"].get("supplement_rescued_candidates", 0) == 1

    # Explicit opt-out `--indel-capture-supplement none`:
    odir_none = tmp_path / "opt_none"
    r_none = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_path),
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
            "--indel-capture-supplement",
            "none",
            "-o",
            str(odir_none),
        ],
    )
    assert r_none.exit_code == 0, r_none.output
    b_none = json.loads((odir_none / "s0_wasp_data_files.json").read_text(encoding="utf-8"))
    assert b_none["indel_capture_supplement"] == "none"
    assert b_none["step1_dispositions"].get("supplement_rescued_candidates", 0) == 0

    # Explicit `--indel-capture-supplement focal-patch-v2` with incompatible `--bam-unclipped-fallback`
    # or `--single` must fail closed:
    r_bad_fb = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_path),
            "--samples",
            "SAMPLE1",
            "--variants",
            "indel",
            "--reference",
            str(ref_fa),
            "--bam-unclipped-fallback",
            "--indel-capture-supplement",
            "focal-patch-v2",
            "-o",
            str(tmp_path / "bad_fb"),
        ],
    )
    assert r_bad_fb.exit_code == 2

    r_bad_se = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_path),
            "--samples",
            "SAMPLE1",
            "--variants",
            "indel",
            "--reference",
            str(ref_fa),
            "--fastq-r1",
            str(fq1),
            "--single",
            "--indel-capture-supplement",
            "focal-patch-v2",
            "-o",
            str(tmp_path / "bad_se"),
        ],
    )
    assert r_bad_se.exit_code == 2

    # Explicit `--indel-capture-supplement focal-patch-v2` end-to-end:
    odir_v2 = tmp_path / "opt_v2"
    r_v2 = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_path),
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
            "--indel-capture-supplement",
            "focal-patch-v2",
            "-o",
            str(odir_v2),
        ],
    )
    assert r_v2.exit_code == 0, r_v2.output
    b_v2_path = odir_v2 / "s0_wasp_data_files.json"
    b_v2 = json.loads(b_v2_path.read_text(encoding="utf-8"))
    assert b_v2["indel_capture_supplement"] == "focal-patch-v2"

    rem_sam = odir_v2 / "rem.sam"
    rem_bam = odir_v2 / "rem.bam"
    with rem_sam.open("wb") as wr_s:
        subprocess.run(
            [
                str(bwa_exe),
                "mem",
                "-M",
                "-h",
                "64,64",
                "-L",
                "5,5",
                str(ref_fa),
                b_v2["remap_fq1"],
                b_v2["remap_fq2"],
            ],
            stdout=wr_s,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(rem_bam), str(rem_sam))
    pysam.index(str(rem_bam))

    filt_bam = odir_v2 / "filt.bam"
    r_fl = runner.invoke(
        map_app,
        [
            "filter-remapped",
            str(rem_bam),
            "--json",
            str(b_v2_path),
            "--emit-haplotype-inferred",
            "-o",
            str(filt_bam),
        ],
    )
    assert r_fl.exit_code == 0, r_fl.output

    cnt_tsv = odir_v2 / "counts.tsv"
    r_cn = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_path),
            "--samples",
            "SAMPLE1",
            "--variants",
            "indel",
            "--reference",
            str(ref_fa),
            "--emit-haplotype-inferred",
            "-o",
            str(cnt_tsv),
        ],
    )
    assert r_cn.exit_code == 0, r_cn.output
    df_main = pl.read_csv(cnt_tsv, separator="\t")
    assert "haplotype_inferred_alt_count" not in df_main.columns
    assert (int(df_main["ref_count"][0]), int(df_main["alt_count"][0])) == (0, 1)

    side_df = pl.read_csv(odir_v2 / "counts.indel_combinatorics_counts.tsv", separator="\t")
    assert int(side_df["haplotype_inferred_alt_count"][0]) == 1

    # Verify SAM tag hygiene (`[MEDIUM-1]`): non-reserved `WH`/`WT` used, ZERO reserved standard `HI:Z` tags,
    # and `[HIGH-3b]` rescued ALT record carries a gapped `I` CIGAR:
    with pysam.AlignmentFile(str(filt_bam), "rb") as chk_bam:
        recs_out = [
            r
            for r in chk_bam.fetch(until_eof=True)
            if not r.is_secondary and not r.is_supplementary
        ]
        assert all(not r.has_tag("HI") and not r.has_tag("HA") for r in recs_out)
        assert any(r.has_tag("WH") and r.has_tag("WT") for r in recs_out)
        assert any("I" in (r.cigarstring or "") for r in recs_out if r.query_name == "v2_alt_54")


def test_cli_joint_mode_patch_v2_upstream_snv_and_hom_del_no_duplicate_bam_records(
    tmp_path: Path,
) -> None:
    r"""Regression test for `[HIGH-3a]`, `[HIGH-3b]`, `[HIGH-3c]`, and `[MEDIUM-1]`:
    In `--variants joint` with an upstream `1/1` deletion (`\Delta_pre = -4`) AND an upstream phased `0|1` SNV
    inside the same cluster, `focal-patch-v2` + `--emit-haplotype-inferred` must:
    1. Emit exact gapped `I` CIGARs anchored to the true focal indel (not the upstream SNV!),
    2. Project coordinates accurately across `\Delta_pre = -4`,
    3. Emit ZERO duplicate primary `(qname, is_read1)` BAM records and ZERO reserved `HI` tags."""
    import random

    import polars as pl
    from typer.testing import CliRunner

    from counting.__main__ import app as count_app
    from mapping.__main__ import app as map_app
    from wasp2.indel_capture_supplement import resolve_bwa_binary

    bwa_exe = resolve_bwa_binary()
    ref_s = "".join(random.Random(20261205).choices("ACGT", k=1800))
    ref_fa = tmp_path / "ref_joint.fa"
    ref_fa.write_text(f">chr1\n{ref_s}\n", encoding="ascii")
    pysam.faidx(str(ref_fa))
    subprocess.run(
        [str(bwa_exe), "index", str(ref_fa)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
    )

    # Upstream `1/1` 4-bp deletion at pos0=500 (`pos1=501`, ref=`ref_s[500:505]`, alt=`ref_s[500]`),
    # upstream `0|1` SNV at pos0=706 (`pos1=707`), focal `0|1` 16-bp insertion at pos0=720 (`pos1=721`):
    hom_del_ref = ref_s[500:505]
    hom_del_alt = ref_s[500]
    snp_ref = ref_s[706]
    snp_alt = "T" if snp_ref != "T" else "A"
    foc_ref = ref_s[720]
    ins_16 = "TAGCTAGCTAGCTAGC"
    foc_alt = foc_ref + ins_16

    vcf_p = tmp_path / "joint.vcf"
    vcf_p.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "##contig=<ID=chr1,length=1800>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE1\n"
        f"chr1\t501\t.\t{hom_del_ref}\t{hom_del_alt}\t.\tPASS\t.\tGT\t1|1\n"
        f"chr1\t707\t.\t{snp_ref}\t{snp_alt}\t.\tPASS\t.\tGT\t0|1\n"
        f"chr1\t721\t.\t{foc_ref}\t{foc_alt}\t.\tPASS\t.\tGT\t0|1\n",
        encoding="ascii",
    )

    # Build true donor ALT chromosome (`1/1` del + `1` SNP + `1` focal 16-bp insertion):
    donor_alt = (
        ref_s[:500]
        + hom_del_alt
        + ref_s[505:706]
        + snp_alt
        + ref_s[707:720]
        + foc_alt
        + ref_s[721:]
    )
    # Focal insertion starts at `720 - 4 = 716` on `donor_alt` (`17` bases `716..733`).
    # Use 50-bp overlapping pair `[700..750)` (`17 bp` left + `16 bp` ins + `17 bp` right -> `< 19 bp` BWA SMEM on both flanks, so S0 is 100% unmapped!):
    r1_s = donor_alt[700:750]
    r2_s = donor_alt[700:750].translate(str.maketrans("ACGT", "TGCA"))[::-1]

    fq1 = tmp_path / "j_1.fq"
    fq2 = tmp_path / "j_2.fq"
    q50 = "I" * 50
    fq1.write_text(f"@j_ins_pair\n{r1_s}\n+\n{q50}\n", encoding="ascii")
    fq2.write_text(f"@j_ins_pair\n{r2_s}\n+\n{q50}\n", encoding="ascii")

    # S0 linear BAM where `j_ins_pair` is unmapped (`0x4`):
    s0_sam = tmp_path / "s0_j.sam"
    s0_bam = tmp_path / "s0_j.bam"
    with s0_sam.open("wb") as ws:
        subprocess.run(
            [str(bwa_exe), "mem", "-M", str(ref_fa), str(fq1), str(fq2)],
            stdout=ws,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(s0_bam), str(s0_sam))
    pysam.index(str(s0_bam))

    runner = CliRunner()
    odir = tmp_path / "out_j"
    r_mr = runner.invoke(
        map_app,
        [
            "make-reads",
            str(s0_bam),
            str(vcf_p),
            "--samples",
            "SAMPLE1",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--fastq-r1",
            str(fq1),
            "--fastq-r2",
            str(fq2),
            "--indel-capture-supplement",
            "focal-patch-v2",
            "-o",
            str(odir),
        ],
    )
    assert r_mr.exit_code == 0, r_mr.output
    bdl_p = odir / "s0_j_wasp_data_files.json"
    bdl = json.loads(bdl_p.read_text(encoding="utf-8"))

    rem_sam = odir / "rem_j.sam"
    rem_bam = odir / "rem_j.bam"
    with rem_sam.open("wb") as wr_s:
        subprocess.run(
            [
                str(bwa_exe),
                "mem",
                "-M",
                "-h",
                "64,64",
                "-L",
                "5,5",
                str(ref_fa),
                bdl["remap_fq1"],
                bdl["remap_fq2"],
            ],
            stdout=wr_s,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    pysam.sort("-o", str(rem_bam), str(rem_sam))
    pysam.index(str(rem_bam))

    filt_bam = odir / "filt_j.bam"
    r_fl = runner.invoke(
        map_app,
        [
            "filter-remapped",
            str(rem_bam),
            "--json",
            str(bdl_p),
            "--emit-haplotype-inferred",
            "-o",
            str(filt_bam),
        ],
    )
    assert r_fl.exit_code == 0, r_fl.output

    with pysam.AlignmentFile(str(filt_bam), "rb") as fb:
        prim = [
            r for r in fb.fetch(until_eof=True) if not r.is_secondary and not r.is_supplementary
        ]
        keys = [(r.query_name, r.is_read1) for r in prim]
        assert len(keys) == len(set(keys)), f"Duplicate primary BAM records found: {keys}"
        assert all(not r.has_tag("HI") and not r.has_tag("HA") for r in prim)
        ins_recs = [r for r in prim if r.query_name == "j_ins_pair"]
        assert len(ins_recs) == 2
        assert any("16I" in (r.cigarstring or "") for r in ins_recs), [
            r.cigarstring for r in ins_recs
        ]

    cnt_tsv = odir / "counts_j.tsv"
    r_cn = runner.invoke(
        count_app,
        [
            "count-variants",
            str(filt_bam),
            str(vcf_p),
            "--samples",
            "SAMPLE1",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--emit-haplotype-inferred",
            "-o",
            str(cnt_tsv),
        ],
    )
    assert r_cn.exit_code == 0, r_cn.output
    df_j = pl.read_csv(cnt_tsv, separator="\t")
    indel_row = df_j.filter(pl.col("pos") == 721)
    assert (int(indel_row["ref_count"][0]), int(indel_row["alt_count"][0])) == (0, 1)
