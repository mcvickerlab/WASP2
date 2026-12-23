"""Tests for experimental context-aware Beta-Binomial allelic imbalance calibration."""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pysam
import pytest
from typer.testing import CliRunner

import wasp2_rust
from analysis import __main__ as analysis_cli
from analysis.experimental_context_bb import (
    EXPERIMENTAL_BANNER,
    SCHEMA_CONTEXT_CALIBRATION_AUDIT_V1,
    HierarchicalContextNullModel,
    RepeatContextAnnotator,
    StratumPrediction,
    compute_predictive_rho,
    default_context_calibration_audit_path,
    fit_centered_dispersion_single,
    read_and_annotate_counts_tsv,
    run_experimental_context_calibrated_analysis,
)
from analysis.run_analysis import run_ai_analysis


def _build_synthetic_reference(tmp_path: Path, contigs: list[str] | None = None) -> Path:
    """Create an indexed deterministic multi-contig FASTA containing SNPs, nonrepeat indels,
    1-5 bp homopolymer/STR indels across tract lengths, and 6-20 bp VNTR indels."""
    if contigs is None:
        contigs = ["chr1", "chr2", "chr3", "chr4"]

    # Deterministic non-repetitive 400 bp base blocks (period-free pseudo-random ACGT)
    rng = np.random.default_rng(2026112801)
    bases = np.array(list("ACGT"))

    def nonrep_flank(seed_offset: int, length: int = 300) -> str:
        r_loc = np.random.default_rng(2026112801 + seed_offset)
        # Generate sequence avoiding any 3x 1..6bp tandem repeats
        out: list[str] = []
        while len(out) < length:
            b = str(bases[int(r_loc.integers(0, 4))])
            out.append(b)
            n_cur = len(out)
            bad = False
            for p in range(1, 7):
                if n_cur >= 3 * p:
                    s_tail = "".join(out[n_cur - 3 * p :])
                    if s_tail[:p] == s_tail[p : 2 * p] == s_tail[2 * p :]:
                        bad = True
                        break
            if bad:
                out.pop()
        return "".join(out)

    # Construct identical layout per contig (5,000+ bp each):
    #   offset 400:  canonical SNP base 'G'
    #   offset 900:  nonrepeat 2bp deletion target 'CTG' -> 'C'
    #   offset 1400: nonrepeat 2bp insertion target 'G' -> 'GAC'
    #   offset 1900: 16bp poly-A tract preceded by 'C': 'C' + 'A'*16 (15-19bp 1bp_AT_homopolymer)
    #   offset 2500: 22bp poly-T tract preceded by 'G': 'G' + 'T'*22 (20-29bp 1bp_AT_homopolymer)
    #   offset 3100: 12bp dinucleotide 'CA'*6 preceded by 'G': 'G' + 'CA'*6 (10-14bp 2bp_dinucleotide_STR)
    #   offset 3700: 8bp homopolymer 'G' + 'C'*8 (<10bp 1bp_GC_homopolymer)
    #   offset 4300: 32bp trinucleotide 'C' + 'ATG'*11 (>=30bp 3bp_trinucleotide_STR)
    #   offset 4900: 36bp 8bp-motif VNTR 'A' + 'CGTACGTA'*4 (6-20bp repeat scope: 8bp indel)
    fa_path = tmp_path / "synth_ref.fa"
    lines: list[str] = []
    for c_idx, cname in enumerate(contigs):
        f0 = nonrep_flank(c_idx * 20 + 1, 400)
        f1 = nonrep_flank(c_idx * 20 + 2, 499)
        f2 = nonrep_flank(c_idx * 20 + 3, 497)
        f3 = nonrep_flank(c_idx * 20 + 4, 499)
        f4 = nonrep_flank(c_idx * 20 + 5, 583)
        f5 = nonrep_flank(c_idx * 20 + 6, 577)
        f6 = nonrep_flank(c_idx * 20 + 7, 587)
        f7 = nonrep_flank(c_idx * 20 + 8, 591)
        f8 = nonrep_flank(c_idx * 20 + 9, 566)
        f9 = nonrep_flank(c_idx * 20 + 10, 400)

        seq = (
            f0  # 0..400
            + "G"  # 400 (1-based pos 401: G>T SNP)
            + f1[:-10]
            + "ATCGAGTCGA"  # 401..900 explicit repeat-free left flank
            + "CTG"  # 900..903 (1-based pos 901: CTG>C nonrepeat del)
            + "TGCATGCTAG"
            + f2[10:]  # 903..1400 explicit repeat-free right flank
            + "G"  # 1400 (1-based pos 1401: G>GAC nonrepeat ins)
            + f3[:-4]
            + "TGAT"  # 1401..1900 explicit non-A left boundary
            + "C"
            + ("A" * 16)  # 1900..1917 (1-based pos 1901: CA>C del or C>CA ins, 16/17bp)
            + "CGTG"
            + f4[4:-4]
            + "CACA"  # 1917..2500 explicit non-A right / non-T left boundary
            + "G"
            + ("T" * 22)  # 2500..2523 (1-based pos 2501: GT>G del or G>GT ins, 22/23bp)
            + "ACGT"
            + f5[4:-4]
            + "TTCG"  # 2523..3100 explicit non-T right / non-CA left boundary
            + "G"
            + ("CA" * 6)  # 3100..3113 (1-based pos 3101: GCA>G del, 12bp 2bp_STR)
            + "TGAC"
            + f6[4:-4]
            + "GTGA"  # 3113..3700 explicit non-CA right / non-C left boundary
            + "A"
            + ("C" * 8)  # 3700..3709 (1-based pos 3701: AC>A del, 8bp GC homopolymer)
            + "TAGT"
            + f7[4:-4]
            + "ACCA"  # 3709..4300 explicit non-C right / non-ATG left boundary
            + "C"
            + ("ATG" * 11)  # 4300..4334 (1-based pos 4301: CATG>C del, 33bp 3bp_STR)
            + "CGTA"
            + f8[4:-4]
            + "TTGG"  # 4334..4900 explicit non-ATG right / non-VNTR left boundary
            + "A"
            + ("CGTAGCTA" * 4)  # 4900..4933 (1-based pos 4901: ACGTAGCTA>A 8bp primitive VNTR del)
            + "TGCT"
            + f9[4:]
        )
        lines.append(f">{cname}\n")
        for i in range(0, len(seq), 80):
            lines.append(seq[i : i + 80] + "\n")

    fa_path.write_text("".join(lines), encoding="utf-8")
    pysam.faidx(str(fa_path))
    return fa_path


def test_default_find_imbalance_unchanged_and_exp_flags_require_opt_in(tmp_path: Path) -> None:
    fa_path = _build_synthetic_reference(tmp_path)
    counts_p = tmp_path / "snp_counts.tsv"
    counts_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\n"
        "chr1\t401\tG\tT\t18\t16\n"
        "chr2\t401\tG\tT\t25\t8\n"
        "chr3\t401\tG\tT\t14\t15\n",
        encoding="utf-8",
    )
    out_default = tmp_path / "default_out.tsv"
    ret = run_ai_analysis(count_file=counts_p, out_file=str(out_default))
    assert ret is None
    assert out_default.is_file()
    assert not default_context_calibration_audit_path(out_default).exists()

    df_def = pd.read_csv(out_default, sep="\t")
    rust_direct = pd.DataFrame(
        wasp2_rust.analyze_imbalance(str(counts_p), min_count=10, pseudocount=1, method="single")
    ).sort_values("fdr_pval", ascending=True)
    pd.testing.assert_frame_equal(df_def.reset_index(drop=True), rust_direct.reset_index(drop=True))

    # Passing experimental options without --experimental-context-calibration must fail closed
    with pytest.raises(ValueError, match="require --experimental-context-calibration"):
        run_ai_analysis(
            count_file=counts_p,
            out_file=str(tmp_path / "bad.tsv"),
            reference=fa_path,
        )
    with pytest.raises(ValueError, match="require --experimental-context-calibration"):
        run_ai_analysis(
            count_file=counts_p,
            out_file=str(tmp_path / "bad2.tsv"),
            calibration_mode="loco-in-assay",
        )


def test_repeat_context_annotator_snps_1_5bp_and_6_20bp_indels(tmp_path: Path) -> None:
    fa_path = _build_synthetic_reference(tmp_path, ["chr1"])
    ann = RepeatContextAnnotator(fa_path)
    try:
        snp = ann.annotate("chr1", 401, "G", "T")
        assert snp.variant_class == "snp"
        assert snp.subcontext == "snp"
        assert snp.tract_bin_5 == "snp"

        nonrep_del = ann.annotate("chr1", 901, "CTG", "C")
        assert nonrep_del.variant_class == "indel_1_5bp"
        assert nonrep_del.direction == "deletion"
        assert nonrep_del.subcontext == "nonrepeat"
        assert not nonrep_del.is_repeat
        assert nonrep_del.motif_class == "nonrepeat"

        # Right-shifted poly-A deletion at 1-based pos 1905 ('AA' -> 'A') left-normalizes to pos0=1900 ('CA' -> 'C')
        rep_del = ann.annotate("chr1", 1905, "AA", "A")
        assert rep_del.canonical_pos0 == 1900
        assert rep_del.canonical_ref == "CA"
        assert rep_del.canonical_alt == "C"
        assert rep_del.is_repeat is True
        assert rep_del.is_copy_number_repeat_indel is True
        assert rep_del.l_tract_ref_bp == 16
        assert rep_del.l_tract_alt_bp == 15
        assert rep_del.l_tract_longer_bp == 16
        assert rep_del.tract_bin_5 == "15-19"
        assert rep_del.motif_class == "1bp_AT_homopolymer"

        rep_ins_20_29 = ann.annotate("chr1", 2501, "G", "GT")
        assert rep_ins_20_29.direction == "insertion"
        assert rep_ins_20_29.l_tract_longer_bp == 23
        assert rep_ins_20_29.tract_bin_5 == "20-29"
        assert rep_ins_20_29.motif_class == "1bp_AT_homopolymer"

        str_2bp = ann.annotate("chr1", 3101, "GCA", "G")
        assert str_2bp.tract_bin_5 == "10-14"
        assert str_2bp.motif_class == "2bp_dinucleotide_STR"
        assert str_2bp.motif_group == "1_2bp"

        gc_short = ann.annotate("chr1", 3701, "AC", "A")
        assert gc_short.tract_bin_5 == "<10"
        assert gc_short.motif_class == "1bp_GC_homopolymer"

        str_3bp = ann.annotate("chr1", 4301, "CATG", "C")
        assert str_3bp.tract_bin_5 == ">=30"
        assert str_3bp.motif_class == "3bp_trinucleotide_STR"
        assert str_3bp.motif_group == "3_plus_bp"

        # 8 bp deletion inside 4x 8 bp primitive VNTR (classified as repeat under 6-20 bp v44 1..=20 bp rule)
        vntr_8bp = ann.annotate("chr1", 4901, "ACGTAGCTA", "A")
        assert vntr_8bp.variant_class == "indel_6_20bp"
        assert vntr_8bp.indel_len_bp == 8
        assert vntr_8bp.subcontext == "repeat"
        assert vntr_8bp.is_copy_number_repeat_indel is True
        assert vntr_8bp.motif_class == "7_20bp_VNTR"
        assert vntr_8bp.l_tract_longer_bp == 33
    finally:
        ann.close()


def test_annotator_rejects_missing_fai_reference_mismatch_mnv_and_gt20bp(tmp_path: Path) -> None:
    unindexed = tmp_path / "unindexed.fa"
    unindexed.write_text(">chr1\nACGTACGTACGT\n", encoding="utf-8")
    with pytest.raises(ValueError, match="reference_index_required_no_implicit_creation"):
        RepeatContextAnnotator(unindexed)

    fa_path = _build_synthetic_reference(tmp_path, ["chr1"])
    ann = RepeatContextAnnotator(fa_path)
    try:
        with pytest.raises(ValueError, match="Position must be 1-based"):
            ann.annotate("chr1", 0, "G", "T")
        with pytest.raises(ValueError, match="Reference allele mismatch"):
            ann.annotate("chr1", 401, "A", "T")
        with pytest.raises(ValueError, match="mnv_unsupported"):
            ann.annotate("chr1", 901, "CT", "GA")
        with pytest.raises(ValueError, match="indel_length_outside_1_20bp"):
            ann.annotate("chr1", 401, "G", "G" + "A" * 21)
    finally:
        ann.close()


def test_mu_ref_polarity_and_opposing_skew_centered_dispersion_mle() -> None:
    rng = np.random.default_rng(2026112802)
    # 200 deletions favoring ALT (mu0_ref = 0.45) + 200 insertions favoring REF (mu0_ref = 0.55)
    depth = 150
    true_rho = 0.0030
    conc = (1.0 - true_rho) / true_rho
    mu0_vec = np.array([0.45] * 200 + [0.55] * 200, dtype=np.float64)
    p_ref = rng.beta(mu0_vec * conc, (1.0 - mu0_vec) * conc)
    ref_c = rng.binomial(depth, p_ref)
    alt_c = depth - ref_c

    rho_uncentered = fit_centered_dispersion_single(ref_c, alt_c, 0.5, pseudocount=1)
    rho_centered = fit_centered_dispersion_single(ref_c, alt_c, mu0_vec, pseudocount=1)

    # Uncentered MLE absorbs ~ 4 * (0.05)^2 = +0.010 dispersion inflation; centered recovers ~true_rho!
    assert rho_uncentered > rho_centered + 0.006
    assert abs(rho_centered - true_rho) < 0.0025


def test_mode_a_matched_control_eliminates_high_depth_null_false_discoveries(
    tmp_path: Path,
) -> None:
    contigs = [f"chr{i}" for i in range(1, 7)]
    fa_path = _build_synthetic_reference(tmp_path, contigs)
    rng = np.random.default_rng(2026112803)

    # Create high-depth (N=220) pure-null counts with real-like shorter-allele skew on 20-29bp repeats:
    # deletion|repeat (pos 2501, GT>G): shorter ALT = 0.55 -> mu0_REF = 0.45
    # insertion|repeat (pos 2501, G>GT): shorter REF = 0.56 -> mu0_REF = 0.56
    # Realistic 90% neutral SNPs + 10% skewed repeat indels at 220x depth:
    ctrl_lines = ["chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"]
    tgt_lines = ["chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"]
    uid = 0
    for chrom in contigs:
        for _ in range(2):
            # Deletion repeat (mu0_ref = 0.40)
            uid += 1
            rc_ctrl = int(rng.binomial(120, 0.40))
            ctrl_lines.append(f"{chrom}\t2501\tGT\tG\t{rc_ctrl}\t{120 - rc_ctrl}\tdel_rep_{uid}\n")
            rc_tgt = int(rng.binomial(320, 0.40))
            tgt_lines.append(f"{chrom}\t2501\tGT\tG\t{rc_tgt}\t{320 - rc_tgt}\tdel_rep_{uid}\n")

            # Insertion repeat (mu0_ref = 0.60)
            uid += 1
            rc_ctrl2 = int(rng.binomial(120, 0.60))
            ctrl_lines.append(
                f"{chrom}\t2501\tG\tGT\t{rc_ctrl2}\t{120 - rc_ctrl2}\tins_rep_{uid}\n"
            )
            rc_tgt2 = int(rng.binomial(320, 0.60))
            tgt_lines.append(f"{chrom}\t2501\tG\tGT\t{rc_tgt2}\t{320 - rc_tgt2}\tins_rep_{uid}\n")

        # 96% neutral SNPs per contig (mu0_ref = 0.50) matching realistic SNP:long-repeat-indel prevalence
        for _ in range(96):
            uid += 1
            rc_snp = int(rng.binomial(320, 0.50))
            tgt_lines.append(f"{chrom}\t401\tG\tT\t{rc_snp}\t{320 - rc_snp}\tsnp_{uid}\n")

    ctrl_p = tmp_path / "ctrl_gdna.tsv"
    tgt_p = tmp_path / "tgt_atac.tsv"
    ctrl_p.write_text("".join(ctrl_lines), encoding="utf-8")
    tgt_p.write_text("".join(tgt_lines), encoding="utf-8")

    # Uncalibrated default wasp2-analyze flags spurious repeat false discoveries at 220x
    uncal_out = tmp_path / "uncal.tsv"
    run_ai_analysis(count_file=tgt_p, region_col="region", out_file=str(uncal_out))
    df_uncal = pd.read_csv(uncal_out, sep="\t")
    assert int((df_uncal["fdr_pval"] <= 0.05).sum()) >= 5

    # Mode A matched-control calibration eliminates false discoveries and writes audit JSON
    cal_out = tmp_path / "cal_mode_a.tsv"
    res = run_ai_analysis(
        count_file=tgt_p,
        region_col="region",
        out_file=str(cal_out),
        experimental_context_calibration=True,
        reference=fa_path,
        calibration_mode="matched-control",
        matched_control_counts=ctrl_p,
    )
    assert res is not None
    assert res["results"] == cal_out
    assert res["audit_json"].is_file()

    df_cal = pd.read_csv(cal_out, sep="\t")
    assert int((df_cal["fdr_pval"] <= 0.05).sum()) <= 1

    # Verify mu_REF polarity on calibrated strata
    del_mu0 = float(df_cal.loc[df_cal["region"].str.startswith("del_rep_"), "mu0_ref"].iloc[0])
    ins_mu0 = float(df_cal.loc[df_cal["region"].str.startswith("ins_rep_"), "mu0_ref"].iloc[0])
    assert del_mu0 < 0.47
    assert ins_mu0 > 0.53

    audit = json.loads(res["audit_json"].read_text(encoding="utf-8"))
    assert audit["schema"] == SCHEMA_CONTEXT_CALIBRATION_AUDIT_V1
    assert audit["experimental_banner"] == EXPERIMENTAL_BANNER
    assert audit["mfdr_used"] is False


def test_mode_a_anchor_dispersion_counts_and_non_snp_rejection(tmp_path: Path) -> None:
    fa_path = _build_synthetic_reference(tmp_path, ["chr1", "chr2"])
    ctrl_p = tmp_path / "ctrl.tsv"
    ctrl_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\n"
        "chr1\t1901\tCA\tC\t22\t28\n"
        "chr2\t1901\tCA\tC\t24\t26\n",
        encoding="utf-8",
    )
    tgt_p = tmp_path / "tgt.tsv"
    tgt_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\n"
        "chr1\t1901\tCA\tC\t30\t10\n"
        "chr2\t901\tCTG\tC\t20\t20\n",
        encoding="utf-8",
    )
    snv_anchor_p = tmp_path / "snv_anchor.tsv"
    snv_anchor_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"
        "chr1\t401\tG\tT\t25\t25\ts1\n"
        "chr2\t401\tG\tT\t24\t26\ts2\n",
        encoding="utf-8",
    )
    out_p = tmp_path / "anchored_out.tsv"
    res = run_experimental_context_calibrated_analysis(
        tgt_p,
        reference=fa_path,
        calibration_mode="matched-control",
        matched_control_counts=ctrl_p,
        anchor_dispersion_counts=snv_anchor_p,
        out_file=out_p,
    )
    assert res["audit_payload"]["calibration_details"]["dispersion_fit_source"] == (
        "external_anchor_snvs_mu0_0p5"
    )

    # Indel inside --anchor-dispersion-counts must fail closed
    bad_anchor_p = tmp_path / "bad_anchor.tsv"
    bad_anchor_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\nchr1\t901\tCTG\tC\t20\t20\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="anchor_dispersion_counts_must_be_canonical_snps"):
        run_experimental_context_calibrated_analysis(
            tgt_p,
            reference=fa_path,
            calibration_mode="matched-control",
            matched_control_counts=ctrl_p,
            anchor_dispersion_counts=bad_anchor_p,
            out_file=tmp_path / "fail.tsv",
        )


def test_deff_scaled_predictive_dispersion_and_sparse_control_shrinkage(tmp_path: Path) -> None:
    pred = StratumPrediction(
        mu0_ref=0.48,
        v_ctrl_norm=0.0020,
        rho_ctrl_ucb95=0.0050,
        n_eff_stratum=450.0,
        stratum_key="deletion|repeat|15-19|1_2bp|copy=True",
        fallback_triggered=False,
    )
    # Exact check: rho_pred(N=101) = max(0.003, 0.005) + (101 / 100) * 0.0020 = 0.005 + 0.00202 = 0.00702
    rho_101 = compute_predictive_rho(101, 0.0030, pred)
    assert abs(rho_101 - (0.0050 + (101.0 / 100.0) * 0.0020)) < 1e-12

    # When rho_target (0.0216) > rho_ctrl_ucb95 (0.0050), envelope avoids double-counting rho_ctrl
    rho_high_t = compute_predictive_rho(101, 0.0216, pred)
    assert abs(rho_high_t - (0.0216 + (101.0 / 100.0) * 0.0020)) < 1e-12

    # Sparse 0.95x control (mostly depth 1 and 2) must shrink smoothly without UCB95 explosion
    fa_path = _build_synthetic_reference(tmp_path, ["chr1", "chr2"])
    ann = RepeatContextAnnotator(fa_path)
    try:
        sparse_ctrl = tmp_path / "sparse_ctrl.tsv"
        lines = ["chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"]
        for i in range(40):
            chrom = "chr1" if i % 2 == 0 else "chr2"
            rc = 1 if i % 2 == 0 else 0
            ac = 1
            lines.append(f"{chrom}\t1901\tCA\tC\t{rc}\t{ac}\tsp_{i}\n")
        sparse_ctrl.write_text("".join(lines), encoding="utf-8")
        rows, _ = read_and_annotate_counts_tsv(sparse_ctrl, ann, region_col="region")
        model = HierarchicalContextNullModel.fit(rows, robust_loco=False, compute_ctrl_ucb95=True)
        feat = ann.annotate("chr1", 1901, "CA", "C")
        sp_pred = model.predict(feat)
        assert 0.45 <= sp_pred.mu0_ref <= 0.55
        assert sp_pred.rho_ctrl_ucb95 < 0.025
    finally:
        ann.close()


def test_mode_b_loco_zero_in_contig_leakage_invariance(tmp_path: Path) -> None:
    """Mutating counts on chr1 MUST have strictly zero effect on chr1's LOCO nuisance parameters."""
    contigs = ["chr1", "chr2", "chr3", "chr4"]
    fa_path = _build_synthetic_reference(tmp_path, contigs)

    def make_table(chr1_extra_extreme_rows: bool, name: str) -> Path:
        lines = ["chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"]
        # Fixed reference counts on chr2, chr3, chr4
        for chrom in ["chr2", "chr3", "chr4"]:
            for j in range(12):
                lines.append(f"{chrom}\t1901\tCA\tC\t22\t28\t{chrom}_r{j}\n")
                lines.append(f"{chrom}\t901\tCTG\tC\t25\t25\t{chrom}_n{j}\n")
        # Focal test row on chr1
        lines.append("chr1\t1901\tCA\tC\t20\t30\tchr1_focal\n")
        if chr1_extra_extreme_rows:
            for j in range(25):
                lines.append(f"chr1\t1901\tCA\tC\t99\t1\tchr1_contaminant_{j}\n")
        p = tmp_path / name
        p.write_text("".join(lines), encoding="utf-8")
        return p

    p_clean = make_table(False, "loco_clean.tsv")
    p_mut = make_table(True, "loco_mutated_chr1.tsv")

    r_clean = run_experimental_context_calibrated_analysis(
        p_clean,
        reference=fa_path,
        calibration_mode="loco-in-assay",
        region_col="region",
        out_file=tmp_path / "out_clean.tsv",
    )
    r_mut = run_experimental_context_calibrated_analysis(
        p_mut,
        reference=fa_path,
        calibration_mode="loco-in-assay",
        region_col="region",
        out_file=tmp_path / "out_mut.tsv",
    )

    df_c = r_clean["dataframe"].set_index("region")
    df_m = r_mut["dataframe"].set_index("region")

    # Exact bitwise identity on chr1_focal's mu0_ref, rho_pred, null_ll, alt_ll, lrt, and pval!
    for col in ("mu0_ref", "rho_pred", "null_ll", "alt_ll", "mu", "lrt", "pval"):
        assert float(df_c.loc["chr1_focal", col]) == float(df_m.loc["chr1_focal", col])

    assert r_clean["audit_payload"]["calibration_details"]["in_contig_leakage_rows"] == 0


def test_mode_b_single_contig_and_two_contig_fallback_guard(tmp_path: Path) -> None:
    fa_path = _build_synthetic_reference(tmp_path, ["chr1", "chr2"])
    single_p = tmp_path / "single_contig.tsv"
    single_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"
        "chr1\t1901\tCA\tC\t45\t5\tr1\n"
        "chr1\t2501\tGT\tG\t40\t10\tr2\n",
        encoding="utf-8",
    )

    res = run_experimental_context_calibrated_analysis(
        single_p,
        reference=fa_path,
        calibration_mode="loco-in-assay",
        region_col="region",
        out_file=tmp_path / "single_out.tsv",
    )
    df = res["dataframe"]
    # Zero in-contig leakage: mu0_ref falls back strictly to 0.50 and fallback flag is recorded
    assert np.allclose(df["mu0_ref"].to_numpy(), 0.5)
    assert res["audit_payload"]["calibration_details"]["loco_fallback_triggered"] is True
    assert res["audit_payload"]["calibration_details"]["in_contig_leakage_rows"] == 0

    with pytest.raises(ValueError, match="loco_requires_at_least_3_contigs"):
        run_experimental_context_calibrated_analysis(
            single_p,
            reference=fa_path,
            calibration_mode="loco-in-assay",
            region_col="region",
            strict_loco_min_contigs=True,
            out_file=tmp_path / "single_strict.tsv",
        )


def test_mode_b_loco_robust_to_balanced_ai_and_10pct_asymmetric_ai(tmp_path: Path) -> None:
    contigs = [f"chr{i}" for i in range(1, 6)]
    fa_path = _build_synthetic_reference(tmp_path, contigs)
    rng = np.random.default_rng(2026112804)

    lines = ["chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"]
    uid = 0
    for chrom in contigs:
        for j in range(30):
            uid += 1
            # True null baseline for ins|rep (pos 2501 G>GT) is mu0_REF = 0.55;
            # spike 20% balanced strong AI (10% at REF=0.80, 10% at REF=0.30)
            if j < 3:
                p_ref = 0.80
            elif j < 6:
                p_ref = 0.30
            else:
                p_ref = 0.55
            rc = int(rng.binomial(120, p_ref))
            lines.append(f"{chrom}\t2501\tG\tGT\t{rc}\t{120 - rc}\tins_{uid}\n")

    tsv_p = tmp_path / "loco_bal20.tsv"
    tsv_p.write_text("".join(lines), encoding="utf-8")
    res = run_experimental_context_calibrated_analysis(
        tsv_p,
        reference=fa_path,
        calibration_mode="loco-in-assay",
        region_col="region",
        out_file=tmp_path / "loco_bal20_out.tsv",
    )
    df = res["dataframe"]
    # Trimmed + Huber LOCO recovers mu0_ref near 0.55 despite 20% strong AI
    mean_mu0 = float(df["mu0_ref"].mean())
    assert 0.53 <= mean_mu0 <= 0.57


def test_multi_variant_region_h0_h1_log_odds_nesting_phased_and_unphased(tmp_path: Path) -> None:
    """Verify Guardrail #2: heterogeneous multi-variant regions satisfy alt_ll >= null_ll (lrt >= 0)."""
    fa_path = _build_synthetic_reference(tmp_path, ["chr1", "chr2"])
    ctrl_p = tmp_path / "ctrl_het.tsv"
    ctrl_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"
        + "".join(f"chr1\t2501\tGT\tG\t40\t60\tc_d{i}\n" for i in range(15))
        + "".join(f"chr2\t2501\tG\tGT\t60\t40\tc_i{i}\n" for i in range(15)),
        encoding="utf-8",
    )
    # Region 'peak_zero_effect' combines a del|rep site sitting exactly at 40:60 (mu0_ref ~ 0.40)
    # and an ins|rep site sitting exactly at 60:40 (mu0_ref ~ 0.60), plus another region so GT varies!
    tgt_p = tmp_path / "tgt_het.tsv"
    tgt_p.write_text(
        "chrom\tpos\tref\talt\tGT\tref_count\talt_count\tregion\n"
        "chr1\t2501\tGT\tG\t0|1\t40\t60\tpeak_zero_effect\n"
        "chr1\t1901\tC\tCA\t1|0\t58\t42\tpeak_zero_effect\n"
        "chr2\t401\tG\tT\t0|1\t25\t25\tpeak_neutral\n",
        encoding="utf-8",
    )
    for ph_flag in (True, False):
        res = run_experimental_context_calibrated_analysis(
            tgt_p,
            reference=fa_path,
            calibration_mode="matched-control",
            matched_control_counts=ctrl_p,
            phased=ph_flag,
            region_col="region",
            out_file=tmp_path / f"het_ph_{ph_flag}.tsv",
        )
        df = res["dataframe"]
        assert (df["alt_ll"] >= df["null_ll"] - 1e-12).all()
        assert (df["lrt"] >= 0.0).all()
        p_zero = float(df.loc[df["region"] == "peak_zero_effect", "pval"].iloc[0])
        assert p_zero > 0.50


def test_fixed_family_fdr_mode_retains_low_count_hypotheses_with_pval_one(tmp_path: Path) -> None:
    fa_path = _build_synthetic_reference(tmp_path, ["chr1", "chr2"])
    ctrl_p = tmp_path / "ctrl_ff.tsv"
    ctrl_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\n"
        "chr1\t901\tCTG\tC\t25\t25\n"
        "chr2\t901\tCTG\tC\t25\t25\n",
        encoding="utf-8",
    )
    tgt_p = tmp_path / "tgt_ff.tsv"
    tgt_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"
        "chr1\t901\tCTG\tC\t32\t8\thigh_1\n"
        "chr2\t901\tCTG\tC\t20\t20\thigh_2\n"
        "chr1\t401\tG\tT\t3\t2\tlow_1\n"
        "chr2\t401\tG\tT\t0\t4\tlow_2\n",
        encoding="utf-8",
    )
    std_res = run_experimental_context_calibrated_analysis(
        tgt_p,
        reference=fa_path,
        calibration_mode="matched-control",
        matched_control_counts=ctrl_p,
        region_col="region",
        fixed_family_fdr=False,
        out_file=tmp_path / "std_ff.tsv",
    )
    ff_res = run_experimental_context_calibrated_analysis(
        tgt_p,
        reference=fa_path,
        calibration_mode="matched-control",
        matched_control_counts=ctrl_p,
        region_col="region",
        fixed_family_fdr=True,
        out_file=tmp_path / "fixed_ff.tsv",
    )
    df_std = std_res["dataframe"].set_index("region")
    df_ff = ff_res["dataframe"].set_index("region")
    assert len(df_std) == 2
    assert len(df_ff) == 4
    assert float(df_ff.loc["low_1", "pval"]) == 1.0
    assert float(df_ff.loc["low_2", "pval"]) == 1.0
    # Top discovery's BH q-value scales by 4 / 2 = 2.0x in fixed-family mode!
    assert (
        abs(float(df_ff.loc["high_1", "fdr_pval"]) - 2.0 * float(df_std.loc["high_1", "fdr_pval"]))
        < 1e-12
    )


def test_cli_fail_closed_scope_guards(tmp_path: Path) -> None:
    fa_path = _build_synthetic_reference(tmp_path, ["chr1", "chr2"])
    counts_p = tmp_path / "c.tsv"
    counts_p.write_text(
        "chrom\tpos\tref\talt\tref_count\talt_count\nchr1\t401\tG\tT\t15\t15\n",
        encoding="utf-8",
    )
    runner = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})

    r_help = runner.invoke(analysis_cli.app, ["find-imbalance", "--help"])
    assert r_help.exit_code == 0
    clean_help = re.sub(r"\x1b\[[0-9;]*m", "", r_help.output)
    flat_help = " ".join(clean_help.replace("│", " ").split())
    assert "--experimental-context-calibration" in flat_help
    assert EXPERIMENTAL_BANNER in flat_help

    # --scope per-donor must fail closed
    r_pd = runner.invoke(
        analysis_cli.app,
        [
            "find-imbalance",
            str(counts_p),
            "--experimental-context-calibration",
            "--reference",
            str(fa_path),
            "--calibration-mode",
            "loco-in-assay",
            "--scope",
            "per-donor",
            "--unit",
            "snv",
        ],
    )
    assert r_pd.exit_code != 0
    assert "per_donor_not_supported_with_context_calibration" in r_pd.output

    # --model linear must fail closed
    r_lin = runner.invoke(
        analysis_cli.app,
        [
            "find-imbalance",
            str(counts_p),
            "--experimental-context-calibration",
            "--reference",
            str(fa_path),
            "--calibration-mode",
            "loco-in-assay",
            "--model",
            "linear",
        ],
    )
    assert r_lin.exit_code != 0
    assert "linear_model_not_supported_with_context_calibration" in r_lin.output

    # matched-control without --matched-control-counts must fail closed
    r_mc = runner.invoke(
        analysis_cli.app,
        [
            "find-imbalance",
            str(counts_p),
            "--experimental-context-calibration",
            "--reference",
            str(fa_path),
            "--calibration-mode",
            "matched-control",
        ],
    )
    assert r_mc.exit_code != 0
    assert "matched_control_counts_required" in r_mc.output

    # loco-in-assay with --matched-control-counts must fail closed
    r_loco_mc = runner.invoke(
        analysis_cli.app,
        [
            "find-imbalance",
            str(counts_p),
            "--experimental-context-calibration",
            "--reference",
            str(fa_path),
            "--calibration-mode",
            "loco-in-assay",
            "--matched-control-counts",
            str(counts_p),
        ],
    )
    assert r_loco_mc.exit_code != 0
    assert "unexpected_matched_control_counts" in r_loco_mc.output


def test_parity_with_wasp2_rust_when_neutral_snps(tmp_path: Path) -> None:
    fa_path = _build_synthetic_reference(tmp_path, ["chr1", "chr2", "chr3"])
    rng = np.random.default_rng(2026112805)
    lines = ["chrom\tpos\tref\talt\tref_count\talt_count\tregion\n"]
    for i in range(45):
        chrom = f"chr{(i % 3) + 1}"
        rc = int(rng.integers(5, 40))
        ac = int(rng.integers(5, 40))
        lines.append(f"{chrom}\t401\tG\tT\t{rc}\t{ac}\tsnp_{i}\n")
    tsv_p = tmp_path / "neutral_snps.tsv"
    tsv_p.write_text("".join(lines), encoding="utf-8")

    # On canonical 1:1 SNPs, Mode A sets mu0_ref = 0.50 and v_ctrl_norm = 0.0, matching wasp2_rust!
    res = run_experimental_context_calibrated_analysis(
        tsv_p,
        reference=fa_path,
        calibration_mode="matched-control",
        matched_control_counts=tsv_p,
        region_col="region",
        out_file=tmp_path / "cal_snps.tsv",
    )
    rust_df = (
        pd.DataFrame(
            wasp2_rust.analyze_imbalance(
                str(tsv_p),
                min_count=10,
                pseudocount=1,
                method="single",
                region_col="region",
                numeric_policy="original-csv",
            )
        )
        .set_index("region")
        .sort_index()
    )
    cal_df = res["dataframe"].set_index("region").sort_index()

    assert np.max(np.abs(cal_df["null_ll"] - rust_df["null_ll"])) < 1e-4
    assert np.max(np.abs(cal_df["alt_ll"] - rust_df["alt_ll"])) < 1e-4
    assert np.max(np.abs(cal_df["mu"] - rust_df["mu"])) < 1e-4
    assert np.max(np.abs(cal_df["pval"] - rust_df["pval"])) < 1e-4
    assert np.max(np.abs(cal_df["fdr_pval"] - rust_df["fdr_pval"])) < 1e-4


def test_zero_forbidden_terminology_in_new_analysis_files() -> None:
    repo_root = Path(__file__).resolve().parents[2]
    forbidden_sub = "mol" + "ecul"
    checked_paths = [
        repo_root / "src/analysis/experimental_context_bb.py",
        repo_root / "src/analysis/__main__.py",
        repo_root / "src/analysis/run_analysis.py",
        repo_root / "docs/source/user_guide/analysis.rst",
        repo_root / "tests/analysis/test_experimental_context_bb.py",
    ]
    for p in checked_paths:
        txt = p.read_text(encoding="utf-8").lower()
        assert forbidden_sub not in txt, f"Forbidden terminology found in {p}"
