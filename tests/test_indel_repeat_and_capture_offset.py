"""Regression tests for indexed FASTA safety, repeat completion, unphased VCFs, and capture-offset analysis."""

from __future__ import annotations

import csv
from pathlib import Path

import pytest


def test_safe_indexed_fasta_eof_uppercase_and_gzip_rejection(tmp_path: Path) -> None:
    import wasp2_rust

    fa = tmp_path / "mini.fa"
    fai = tmp_path / "mini.fa.fai"
    fa.write_bytes(b">chr1\r\nacgtN\r\nTTggA\r\n>chr2\nggccAAtt")
    fai.write_text("chr1\t10\t7\t5\t7\nchr2\t8\t27\t8\t9\n", encoding="ascii")

    seqs = wasp2_rust.fetch_fasta_windows_batch_py(
        str(fa),
        [("chr1", 0, 10), ("chr2", 0, 8), ("chr2", 4, 50)],
    )
    assert seqs == ["ACGTNTTGGA", "GGCCAATT", "AATT"]

    gz_fa = tmp_path / "fake.fa"
    gz_fai = tmp_path / "fake.fa.fai"
    gz_fa.write_bytes(bytes([0x1F, 0x8B, 0x08, 0x00, 0xAA, 0xBB]))
    gz_fai.write_text("chr1\t2\t0\t2\t3\n", encoding="ascii")
    with pytest.raises((OSError, ValueError)):
        wasp2_rust.fetch_fasta_windows_batch_py(str(gz_fa), [("chr1", 0, 2)])


def test_v7a_repeat_certificate_certifies_unique_mate_and_rejects_dual_repeat(
    tmp_path: Path,
) -> None:
    import wasp2_rust

    # Construct 3 kb reference with a 300 bp high-copy repeat (copied 70 times!) + unique flank:
    rep_unit = "ACGT" * 75  # 300 bp
    # Build unique deterministic 600 bp sequence:
    x = 0x1234_5678_9ABC_DEF0
    bases = "ACGT"
    uniq = []
    for _ in range(1200):
        x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
        x ^= (x >> 7) & 0xFFFFFFFFFFFFFFFF
        x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
        uniq.append(bases[x & 3])
    uniq_s = "".join(uniq)

    contig1 = uniq_s[:500] + "G" + uniq_s[500:900] + rep_unit + uniq_s[900:1200]
    many_reps = ("NNNN" + rep_unit) * 70
    fa = tmp_path / "ref_rep.fa"
    fa.write_text(f">chr1\n{contig1}\n>chrRep\n{many_reps}\n", encoding="ascii")
    import pysam

    pysam.faidx(str(fa))

    cl = {
        "cluster_id": "chr1_0_1501",
        "chrom": "chr1",
        "window_start0": 0,
        "window_end0": len(contig1),
        "capture_lo0": 480,
        "capture_hi0": 525,
        "full_reference": contig1,
        "sites": [(500, ["G", "GTACGTACGT"], 0, 1, 1, True, False, "chr1:501:G:GTACGTACGT")],
        "focal_locus_ids": ["chr1:501:G:GTACGTACGT"],
    }

    # Case 1: R1 spans focal indel in unique sequence (`460..560`), R2 sits inside the 70-copy repeat (`950..1050` rc):
    from wasp2.combinatorics_indels import rc_seq

    r1_ok = contig1[460:560]
    r2_rep = rc_seq(contig1[950:1050])
    ev_ok = {
        "qname": "frag_unique_anchor",
        "cluster_index": 0,
        "r1_seq": r1_ok,
        "r1_qual": [37] * 100,
        "r2_seq": r2_rep,
        "r2_qual": [37] * 100,
        "cycle_len": 100,
        "decoy_windows": [],
        "decoy_windows_are_unidirectional": True,
        "mapper_search_incomplete": True,
    }
    # Case 2: BOTH mates sit inside the 70-copy repeat -> MUST fail closed (`False`)!
    ev_dual_rep = {
        **ev_ok,
        "qname": "frag_dual_repeat",
        "r1_seq": rep_unit[:100],
        "r2_seq": rc_seq(rep_unit[150:250]),
    }
    # Case 3: Split-read `has_split_or_discordant_evidence = True` -> MUST fail closed (`False`)!
    ev_split = {
        **ev_ok,
        "qname": "frag_split_sa",
        "has_split_or_discordant_evidence": True,
    }

    certs, _stats = wasp2_rust.certify_repeat_incomplete_batch_py(
        str(fa),
        [(cl, ev_ok, "twin5p"), (cl, ev_dual_rep, "twin5p"), (cl, ev_split, "twin5p")],
        20,
        2,
    )
    assert certs[0][0] is True
    assert certs[1][0] is False
    assert certs[2][0] is False


def test_colocalized_snv_and_indel_dedupe_and_offset_modes(tmp_path: Path) -> None:
    from analysis.run_analysis import WaspAnalysisData, run_ai_analysis

    counts = tmp_path / "counts.tsv"
    counts.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        "chr1\t500\tA\tG\t0|1\tpeakA\t50\t50\t0\n"
        "chr1\t500\tA\tACGTACGT\t0|1\tpeakA\t40\t60\t0\n"
        "chr1\t900\tC\tT\t1|0\tpeakB\t55\t45\t0\n",
        encoding="ascii",
    )
    out_def = tmp_path / "out_def.tsv"
    out_none = tmp_path / "out_none.tsv"
    run_ai_analysis(counts, phased=True, out_file=str(out_def))
    run_ai_analysis(counts, phased=True, out_file=str(out_none), capture_offset_mode="none")
    assert out_def.read_bytes() == out_none.read_bytes()

    rows_def = {
        r["region"]: r for r in csv.DictReader(out_def.open("r", encoding="utf-8"), delimiter="\t")
    }
    assert int(rows_def["peakA"]["snp_count"]) == 2

    # Check WaspAnalysisData ignores new haplotype_inferred / se_log_eta metadata columns:
    sidecar = tmp_path / "sidecar.tsv"
    sidecar.write_text(
        "chrom\tpos\tref\talt\tGT\tref_count\talt_count\tse_log_eta\t"
        "haplotype_inferred_ref_count\thaplotype_inferred_alt_count\t"
        "haplotype_inferred_only_ref_count\thaplotype_inferred_only_alt_count\t"
        "combined_direct_plus_inferred_ref_count\tcombined_direct_plus_inferred_alt_count\n"
        "chr1\t500\tA\tG\t0|1\t20\t20\t0.02\t2\t2\t0\t0\t20\t20\n",
        encoding="ascii",
    )
    wad = WaspAnalysisData(sidecar, min_count=1)
    assert wad.region_col is None

    # Verify co-localized SNV + indel at `chr1:500` with `region_col=None` (both global
    # per-variant AND `--scope per-donor --unit snv`) emits 2 distinct rows without `MergeError`!
    pv_counts = tmp_path / "pv_coloc.tsv"
    pv_counts.write_text(
        "donor_id\tchrom\tpos\tref\talt\tGT\tref_count\talt_count\n"
        "D1\tchr1\t500\tA\tG\t0|1\t30\t30\n"
        "D1\tchr1\t500\tA\tACGTACGT\t0|1\t25\t25\n"
        + "".join(f"D1\tchr1\t{600 + k * 10}\tC\tT\t0|1\t20\t20\n" for k in range(50)),
        encoding="ascii",
    )
    out_pv_glob = tmp_path / "out_pv_glob.tsv"
    run_ai_analysis(pv_counts, per_variant=True, phased=True, out_file=str(out_pv_glob))
    glob_regs = {
        r["region"] for r in csv.DictReader(out_pv_glob.open("r", encoding="utf-8"), delimiter="\t")
    }
    assert "chr1_500_A_G" in glob_regs and "chr1_500_A_ACGTACGT" in glob_regs

    out_pd_snv = tmp_path / "out_pd_snv.tsv"
    run_ai_analysis(
        pv_counts, scope="per-donor", unit="snv", min_donor_observations=5, out_file=str(out_pd_snv)
    )
    pd_rows = list(csv.DictReader(out_pd_snv.open("r", encoding="utf-8"), delimiter="\t"))
    assert sum(1 for r in pd_rows if int(r["pos"]) == 500) == 2

    # Verify `--scope per-donor` + `--capture-offset-mode != none` raises `ValueError` instead of silently ignoring!
    with pytest.raises(ValueError, match="capture-offset-mode"):
        run_ai_analysis(
            pv_counts,
            scope="per-donor",
            unit="snv",
            capture_offset_mode="fixed-eta",
            capture_offset_value=1.15,
            out_file=str(tmp_path / "bad.tsv"),
        )


def test_v7a_boundary_straddling_paralog_emits_intact_decoy_window(tmp_path: Path) -> None:
    """Regression: A tandem paralog straddling `window_start0 = 1000` (`[850, 1150)`)
    must be emitted 100% intact in `extra_decs` rather than truncated at `1000`!"""
    import pysam

    import wasp2_rust
    from wasp2.combinatorics_indels import rc_seq

    x = 0xCAFE_BABE_1234_5678
    bases = "ACGT"
    seq_chars = []
    for _ in range(3200):
        x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
        x ^= (x >> 7) & 0xFFFFFFFFFFFFFFFF
        x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
        seq_chars.append(bases[x & 3])
    base_chr = "".join(seq_chars)
    rep_block = "TGCA" * 75  # 300 bp high-copy repeat
    # Focal indel at `2000`, `window_start0 = 1000..3000`.
    # Plant an exact 300 bp paralog of `[1950..2250)` right across `win_lo0 = 1000` at `[850..1150)`!
    focal_slice = base_chr[1950:2250]
    chr1 = base_chr[:850] + focal_slice + base_chr[1150:2300] + rep_block + base_chr[2600:]
    chr_rep = ("NNNN" + rep_block) * 70
    fa = tmp_path / "bound_ref.fa"
    fa.write_text(f">chr1\n{chr1}\n>chrRep\n{chr_rep}\n", encoding="ascii")
    pysam.faidx(str(fa))

    cl = {
        "cluster_id": "chr1_1000_3000",
        "chrom": "chr1",
        "window_start0": 1000,
        "window_end0": 3000,
        "capture_lo0": 1980,
        "capture_hi0": 2025,
        "full_reference": chr1[1000:3000],
        "sites": [
            (2000, [chr1[2000], chr1[2000] + "ACGTACGTAC"], 0, 1, 1, True, False, "chr1:2001:N:INS")
        ],
        "focal_locus_ids": ["chr1:2001:N:INS"],
    }
    # R1 spans `[1960..2060)` (copied at `[860..960)`!), R2 spans `[2120..2220)` (copied at `[1020..1120)` across `win_lo0=1000`!):
    r1_s = chr1[1960:2060]
    r2_s = rc_seq(chr1[2120:2220])
    ev = {
        "qname": "frag_boundary_paralog",
        "cluster_index": 0,
        "r1_seq": r1_s,
        "r1_qual": [37] * 100,
        "r2_seq": r2_s,
        "r2_qual": [37] * 100,
        "cycle_len": 100,
        "decoy_windows": [],
        "decoy_windows_are_unidirectional": True,
        "mapper_search_incomplete": True,
    }
    certs, _ = wasp2_rust.certify_repeat_incomplete_batch_py(str(fa), [(cl, ev, "twin5p")], 20, 2)
    cert_ok, extra_decs = certs[0]
    assert cert_ok is True
    # Verify `[850..1150)` (`focal_slice`) is 100% present intact inside `extra_decs` AND causes evaluator rejection!
    assert any(focal_slice in w for w in extra_decs), (
        "Boundary-straddling paralog [850..1150) was truncated!"
    )
    ev_after = {**ev, "mapper_search_incomplete": False, "decoy_windows": extra_decs}
    res = wasp2_rust.evaluate_combinatorics_remap_batch_py(
        [cl], [ev_after], "twin5p", "marginalized", 20, 1
    )
    assert res[0]["verdicts"][0]["accepted_1b"] is False
    assert res[0]["verdicts"][0]["reason"] == "observed_decoy_competition"

    # Also verify Theorem 2.4' `< 50 kb` split-exon cis-retrocopy guard STILL fails closed (`cert_ok is False`)
    # when the sole low-copy anchor mate (`R1`, with `R2` inside the 70-copy repeat `rep_block`) has its
    # blocks split across a `4,000 bp` intron (`Exon 1` at `6000`, `Exon 2` at `10000`)!
    ex1 = chr1[1960:1992]  # 32 bp (`2` blocks)
    ex2 = chr1[1992:2060]  # 68 bp (`2+` blocks)
    intron_4k = base_chr[:1000] * 4
    chr1_retro = chr1 + base_chr[:2800] + ex1 + intron_4k + ex2 + base_chr[2800:]
    fa_retro = tmp_path / "retro_ref.fa"
    fa_retro.write_text(f">chr1\n{chr1_retro}\n>chrRep\n{chr_rep}\n", encoding="ascii")
    pysam.faidx(str(fa_retro))
    ev_retro = {**ev, "r2_seq": rc_seq(chr1[2320:2420])}
    certs_retro, st_retro = wasp2_rust.certify_repeat_incomplete_batch_py(
        str(fa_retro), [(cl, ev_retro, "twin5p")], 20, 2
    )
    assert certs_retro[0][0] is False
    assert st_retro["rejected_dual_repeat_or_window_cap"] == 1


def test_unphased_vcf_dense_neighbor_snvs_iupac_masking(tmp_path: Path) -> None:
    """Regression: Genuinely unphased `0/1` VCF (`0/1` focal indel + `11` unphased `0/1`
    neighbor SNVs inside the `600 bp` flank) must retain the `0/1` focal indel as a first-class
    target AND IUPAC-mask excess unphased SNVs beyond the `8`-axis DAG cap (`0` REF bias)."""
    import pysam

    from wasp2.combinatorics_indels import parse_vcf_for_combinatorics

    x = 0x9F01_2026_ABCD_EF01
    bases = "ACGT"
    seq_l = []
    for _ in range(2400):
        x ^= (x << 13) & 0xFFFFFFFFFFFFFFFF
        x ^= (x >> 7) & 0xFFFFFFFFFFFFFFFF
        x ^= (x << 17) & 0xFFFFFFFFFFFFFFFF
        seq_l.append(bases[x & 3])
    ref_s = "".join(seq_l)
    fa = tmp_path / "unph_ref.fa"
    fa.write_text(f">chr1\n{ref_s}\n", encoding="ascii")
    pysam.faidx(str(fa))

    focal_p0 = 1200
    vcf_lines = [
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=2400>\n",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMP1\n",
    ]
    # Add 11 unphased `0/1` neighbor SNVs around `focal_p0` + 1 unphased `0/1` focal 8 bp insertion:
    snp_offsets = [-480, -400, -320, -240, -160, -80, 80, 160, 240, 320, 420]
    entries: list[tuple[int, str, str]] = []
    for off in snp_offsets:
        p0 = focal_p0 + off
        rb = ref_s[p0]
        ab = "T" if rb != "T" else "C"
        entries.append((p0, rb, ab))
    entries.append((focal_p0, ref_s[focal_p0], ref_s[focal_p0] + "ACGTACGT"))
    entries.sort(key=lambda t: t[0])
    for p0, rb, ab in entries:
        vcf_lines.append(f"chr1\t{p0 + 1}\t.\t{rb}\t{ab}\t60\tPASS\t.\tGT\t0/1\n")

    vcf_p = tmp_path / "unphased.vcf"
    vcf_p.write_text("".join(vcf_lines), encoding="ascii")

    parsed = parse_vcf_for_combinatorics(
        variant_file=vcf_p,
        ref_path=fa,
        contig_lengths={"chr1": len(ref_s)},
        selected_sample="SAMP1",
        max_indel_len=20,
        variants_mode="indel",
    )
    assert len(parsed["focal_indels"]) == 1
    assert len(parsed["clusters"]) == 1
    cl = parsed["clusters"][0]
    # All 12 sites (1 focal indel + 8 nearest unphased SNVs + 3 distant IUPAC-masked SNVs) are preserved:
    assert len(cl["sites"]) == 12
    focal_sites = [s for s in cl["sites"] if s[5] is True]
    unmasked_unphased_bg = [s for s in cl["sites"] if not s[5] and s[4] is None and not s[6]]
    masked_excess_bg = [s for s in cl["sites"] if not s[5] and s[6] is True]
    assert len(focal_sites) == 1
    assert len(unmasked_unphased_bg) == 8
    assert len(masked_excess_bg) == 3
