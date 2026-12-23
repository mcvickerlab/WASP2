"""Deterministic stress, numerical extremes, thread-invariance, and memory-ceiling tests.

Runs fast (<15s) under default settings for routine validation and scales up
deterministically when ``WASP2_STRESS_SCALE=extended`` is set (e.g., in scheduled CI).
"""

from __future__ import annotations

import importlib.util
import json
import math
import os
import random
import subprocess
import sys
import tracemalloc
from pathlib import Path
from typing import Any

import pysam
import pytest

import wasp2_rust

ROOT = Path(__file__).resolve().parents[1]


def _stress_scale() -> str:
    raw = os.environ.get("WASP2_STRESS_SCALE", "default").strip().lower()
    return "extended" if raw in {"extended", "full", "ci", "large"} else "default"


def _load_combinatorics_module():
    """Import ``wasp2.combinatorics_indels`` with worktree fallback if an older wheel is installed."""
    import wasp2.combinatorics_indels as mod

    if hasattr(mod, "_indexed_window_expand_and_slice"):
        return mod

    src_pkg = ROOT / "src" / "wasp2"
    alt_spec = importlib.util.spec_from_file_location(
        "wasp2.alt_projection", src_pkg / "alt_projection.py"
    )
    assert alt_spec is not None and alt_spec.loader is not None
    alt_mod = importlib.util.module_from_spec(alt_spec)
    sys.modules["wasp2.alt_projection"] = alt_mod
    alt_spec.loader.exec_module(alt_mod)

    ci_spec = importlib.util.spec_from_file_location(
        "_wasp2_worktree_combinatorics_indels", src_pkg / "combinatorics_indels.py"
    )
    assert ci_spec is not None and ci_spec.loader is not None
    ci_mod = importlib.util.module_from_spec(ci_spec)
    ci_spec.loader.exec_module(ci_mod)
    return ci_mod


def _assert_finite_valid_results(results: list[dict[str, Any]]) -> None:
    assert results, "Expected non-empty analysis results"
    for row in results:
        for key in ("mu", "null_ll", "alt_ll", "lrt", "pval", "fdr_pval"):
            val = float(row[key])
            assert math.isfinite(val), f"Non-finite {key}={val!r} in row {row}"
        assert 0.0 <= float(row["mu"]) <= 1.0, f"mu out of bounds: {row}"
        assert float(row["lrt"]) >= -1e-9, f"negative LRT: {row}"
        assert 0.0 <= float(row["pval"]) <= 1.0, f"pval out of bounds: {row}"
        assert 0.0 <= float(row["fdr_pval"]) <= 1.0, f"fdr_pval out of bounds: {row}"
        assert float(row["fdr_pval"]) >= float(row["pval"]) - 1e-12, f"BH violated: {row}"
        assert float(row["alt_ll"]) >= float(row["null_ll"]) - 1e-4, f"alt_ll < null_ll: {row}"


def _naive_window_expand_and_slice(
    clean_sites: list[dict[str, Any]],
    merged_spans: list[list[int]] | list[tuple[int, int]],
    contig_len: int,
    eff_flank_bp: int,
) -> list[tuple[int, int, list[dict[str, Any]]]]:
    """Exact quadratic double-scan oracle for cluster window expansion and slicing."""
    out: list[tuple[int, int, list[dict[str, Any]]]] = []
    for sp_lo, sp_hi in merged_spans:
        win_lo0 = max(0, sp_lo - eff_flank_bp)
        win_hi0 = min(contig_len, sp_hi + eff_flank_bp)
        for s in clean_sites:
            s_lo = int(s["pos0"])
            s_hi = s_lo + len(str(s["alleles"][0]))
            if s_lo < win_lo0 < s_hi:
                win_lo0 = s_lo
            if s_lo < win_hi0 < s_hi:
                win_hi0 = s_hi
        in_win = [
            s
            for s in clean_sites
            if int(s["pos0"]) >= win_lo0 and int(s["pos0"]) + len(str(s["alleles"][0])) <= win_hi0
        ]
        out.append((win_lo0, win_hi0, in_win))
    return out


def _make_deterministic_seq(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choices("ACGT", k=length))


def _rc_seq(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


# ---------------------------------------------------------------------------
# 1. Extreme sequencing depths (> 65,535 adjusted votes)
# ---------------------------------------------------------------------------


def test_extreme_sequencing_depths_auto_fallback_and_centered_fail_closed(tmp_path: Path) -> None:
    """Verify NumericPolicy::Auto falls back to Wide above 65,535 while centered fails closed."""
    # Exact boundary: 32766 + 32767 + 2*1 == 65535 -> explicit centered must succeed.
    at_limit = tmp_path / "at_limit.tsv"
    at_limit.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        "chr1\t10\tA\tG\t0|1\tr_limit\t32766\t32767\t0\n",
        encoding="utf-8",
    )
    out_limit = wasp2_rust.analyze_imbalance_run(
        str(at_limit), region_col="region", pseudocount=1, rho=0.01, numeric_policy="centered"
    )
    assert out_limit["numeric_policy"] == "centered"
    _assert_finite_valid_results(out_limit["results"])

    # Just above boundary: 32767 + 32767 + 2*1 == 65536 -> Auto falls back to Wide, centered fails.
    over_limit = tmp_path / "over_limit.tsv"
    over_limit.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        "chr1\t10\tA\tG\t0|1\tr_over\t32767\t32767\t0\n",
        encoding="utf-8",
    )
    out_over_auto = wasp2_rust.analyze_imbalance_run(
        str(over_limit), region_col="region", pseudocount=1, rho=0.01
    )
    assert out_over_auto["numeric_policy"] == "wide"
    _assert_finite_valid_results(out_over_auto["results"])
    assert out_over_auto["results"][0]["pval"] == pytest.approx(1.0, abs=1e-6)

    with pytest.raises(RuntimeError, match="65535"):
        wasp2_rust.analyze_imbalance_run(
            str(over_limit),
            region_col="region",
            pseudocount=1,
            rho=0.01,
            numeric_policy="centered",
        )

    # Multi-region extreme depths: ultra-deep balanced, ultra-deep imbalanced, and multi-SNP sum > 65535.
    deep_multi = tmp_path / "deep_multi.tsv"
    rows = [
        "chr1\t100\tA\tG\t0|1\tr_balanced_500k\t250000\t250000\t0",
        "chr1\t200\tA\tG\t0|1\tr_imbalanced_300k\t180000\t120000\t0",
        "chr1\t300\tC\tT\t0|1\tr_multi_snp_80k\t10000\t10000\t0",
        "chr1\t310\tC\tT\t0|1\tr_multi_snp_80k\t10000\t10000\t0",
        "chr1\t320\tC\tT\t0|1\tr_multi_snp_80k\t10000\t10000\t0",
        "chr1\t330\tC\tT\t0|1\tr_multi_snp_80k\t10000\t10000\t0",
    ]
    if _stress_scale() == "extended":
        rows.append("chr1\t400\tG\tA\t0|1\tr_million\t550000\t450000\t0")
    deep_multi.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        + "\n".join(rows)
        + "\n",
        encoding="utf-8",
    )
    out_deep = wasp2_rust.analyze_imbalance_run(str(deep_multi), region_col="region", pseudocount=1)
    assert out_deep["numeric_policy"] == "wide"
    _assert_finite_valid_results(out_deep["results"])
    by_region = {r["region"]: r for r in out_deep["results"]}
    assert by_region["r_balanced_500k"]["mu"] == pytest.approx(0.5, abs=1e-4)
    assert by_region["r_balanced_500k"]["pval"] == pytest.approx(1.0, abs=1e-4)
    assert by_region["r_imbalanced_300k"]["mu"] == pytest.approx(0.6, abs=1e-3)
    assert by_region["r_imbalanced_300k"]["lrt"] > 5.0
    assert by_region["r_imbalanced_300k"]["pval"] < 0.05

    with pytest.raises(RuntimeError, match="65535"):
        wasp2_rust.analyze_imbalance_run(
            str(deep_multi), region_col="region", pseudocount=1, numeric_policy="centered"
        )


# ---------------------------------------------------------------------------
# 2. Zero-count, 1-site, and high-dispersion boundary regimes (single & linear)
# ---------------------------------------------------------------------------


def test_zero_and_boundary_allele_counts_single_and_linear(tmp_path: Path) -> None:
    """Test zero counts, 1-site regions, and high dispersion for single and linear models."""
    if hasattr(wasp2_rust, "research_linear_enabled"):
        assert wasp2_rust.research_linear_enabled() is True

    # Single-region 1-site boundary cases for --model single
    for label, ref_c, alt_c in [("all_alt", 0, 40), ("all_ref", 40, 0), ("balanced", 20, 20)]:
        single_path = tmp_path / f"single_{label}.tsv"
        single_path.write_text(
            "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
            f"chr1\t10\tA\tG\t0|1\t{label}\t{ref_c}\t{alt_c}\t0\n",
            encoding="utf-8",
        )
        for pc in (0, 1):
            out = wasp2_rust.analyze_imbalance_run(
                str(single_path), region_col="region", method="single", pseudocount=pc
            )
            _assert_finite_valid_results(out["results"])
            assert len(out["results"]) == 1

    # Zero-count + high-dispersion + multi-depth panel for BOTH single and linear models
    n_extra = 80 if _stress_scale() == "extended" else 20
    rng = random.Random(20261219)
    panel_rows = [
        "chr1\t10\tA\tG\t0|1\tr_zero_ref\t0\t50\t0",
        "chr1\t20\tA\tG\t0|1\tr_zero_alt\t50\t0\t0",
        "chr1\t30\tA\tG\t0|1\tr_zero_ref_deep\t0\t500\t0",
        "chr1\t40\tA\tG\t0|1\tr_zero_alt_deep\t500\t0\t0",
        "chr1\t50\tC\tT\t0|1\tr_extreme_hi\t999\t1\t0",
        "chr1\t60\tC\tT\t0|1\tr_extreme_lo\t1\t999\t0",
        "chr1\t70\tG\tA\t0|1\tr_low_depth\t10\t0\t0",
        "chr1\t80\tG\tA\t0|1\tr_bal_mid\t75\t75\t0",
    ]
    for idx in range(n_extra):
        depth = rng.choice([12, 25, 60, 150, 400, 1200])
        # High-dispersion bimodal split alternating strongly ref-biased and alt-biased
        frac = 0.03 if idx % 3 == 0 else (0.97 if idx % 3 == 1 else 0.5)
        ref_c = max(0, min(depth, int(round(depth * frac))))
        alt_c = depth - ref_c
        panel_rows.append(f"chr1\t{200 + idx * 10}\tA\tG\t0|1\tr_hd_{idx:03d}\t{ref_c}\t{alt_c}\t0")

    panel_path = tmp_path / "boundary_panel.tsv"
    panel_path.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        + "\n".join(panel_rows)
        + "\n",
        encoding="utf-8",
    )

    for method in ("single", "linear"):
        for pc in (0, 1):
            out = wasp2_rust.analyze_imbalance_run(
                str(panel_path),
                region_col="region",
                method=method,
                pseudocount=pc,
                min_count=10,
            )
            _assert_finite_valid_results(out["results"])
            assert len(out["results"]) == len(panel_rows)
            if method == "linear":
                assert math.isfinite(float(out["linear_d1"]))
                assert math.isfinite(float(out["linear_d2"]))
            else:
                assert math.isfinite(float(out["rho"]))
                assert 0.0 < float(out["rho"]) < 1.0

    # Explicit centered must fail closed on zero-count pseudocount=0 and on linear model
    with pytest.raises(RuntimeError, match="positive after pseudocounts"):
        wasp2_rust.analyze_imbalance_run(
            str(panel_path),
            region_col="region",
            method="single",
            pseudocount=0,
            numeric_policy="centered",
        )
    if hasattr(wasp2_rust, "research_linear_enabled"):
        with pytest.raises(RuntimeError, match="single dispersion"):
            wasp2_rust.analyze_imbalance_run(
                str(panel_path),
                region_col="region",
                method="linear",
                pseudocount=1,
                numeric_policy="centered",
            )


# ---------------------------------------------------------------------------
# 3. Thread invariance across 1, 2, and 4 threads (counting + statistical)
# ---------------------------------------------------------------------------


def test_thread_invariance_counting_and_statistics(tmp_path: Path) -> None:
    """Verify bitwise-identical bulk/SC counting and statistical outputs across 1, 2, 4 threads."""
    rng = random.Random(424242)
    chroms = ["chr1", "chr2", "chr3"]
    bam_path = tmp_path / "multi_chrom.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": c, "LN": 5000} for c in chroms],
    }

    sites_bulk: list[tuple[str, int, str, str]] = []
    for c in chroms:
        for pos1 in (101, 201, 301, 401):
            sites_bulk.append((c, pos1, "A", "G"))
    sites_sc = [(idx, c, p, r, a) for idx, (c, p, r, a) in enumerate(sites_bulk)]
    barcodes = [f"CELL_{i:02d}" for i in range(8)]
    cell_map = {bc: idx for idx, bc in enumerate(barcodes)}

    n_frags_per_chrom = 300 if _stress_scale() == "extended" else 80
    unsorted = tmp_path / "multi_chrom.unsorted.bam"
    with pysam.AlignmentFile(unsorted, "wb", header=header) as wb:
        for tid, _chrom in enumerate(chroms):
            for fi in range(n_frags_per_chrom):
                qname = f"frag_{tid}_{fi:04d}"
                pos0 = rng.choice([100, 200, 300, 400])
                bc = rng.choice(barcodes) if fi % 9 != 0 else None
                base1 = rng.choice(["A", "G", "C"])
                # Mix agreeing mates, conflicting mates, and low-quality mates
                base2 = base1 if fi % 4 != 0 else ("G" if base1 == "A" else "A")
                qual1 = 35 if fi % 7 != 0 else 4
                qual2 = 35 if fi % 11 != 0 else 4
                for flag, base, qual in ((65, base1, qual1), (129, base2, qual2)):
                    read = pysam.AlignedSegment(wb.header)
                    read.query_name = qname
                    read.reference_id = tid
                    read.reference_start = pos0
                    read.flag = flag
                    read.mapping_quality = 60
                    read.cigarstring = "20M"
                    read.query_sequence = base + "A" * 19
                    read.query_qualities = pysam.qualitystring_to_array(
                        chr(33 + qual) + chr(33 + 35) * 19
                    )
                    if bc is not None:
                        read.set_tag("CB", bc)
                    wb.write(read)
    pysam.sort("-o", str(bam_path), str(unsorted))
    unsorted.unlink()
    pysam.index(str(bam_path))

    bulk_counter = wasp2_rust.BamCounter(str(bam_path))
    sc_counter = wasp2_rust.BamCounterSC(str(bam_path))

    bulk_by_threads = {t: bulk_counter.count_alleles(sites_bulk, 10, t) for t in (1, 2, 4)}
    assert bulk_by_threads[1] == bulk_by_threads[2] == bulk_by_threads[4]
    assert sum(r + a for r, a, _ in bulk_by_threads[1]) > 0

    sc_by_threads = {}
    stats_by_threads = {}
    for t in (1, 2, 4):
        counts, stats = sc_counter.count_bc_alleles_with_stats(sites_sc, cell_map, 10, t)
        sc_by_threads[t] = sorted(counts)
        stats_by_threads[t] = stats
    assert sc_by_threads[1] == sc_by_threads[2] == sc_by_threads[4]
    assert stats_by_threads[1] == stats_by_threads[2] == stats_by_threads[4]
    assert len(sc_by_threads[1]) > 0

    # Statistical Rayon thread invariance across 1, 2, and 4 threads (fresh pools via subprocess)
    n_regions = 120 if _stress_scale() == "extended" else 40
    stat_rows = []
    for idx in range(n_regions):
        depth = 20 + (idx * 17) % 300
        ref_c = max(1, min(depth - 1, int(depth * (0.35 + 0.3 * ((idx * 7) % 11) / 10.0))))
        alt_c = depth - ref_c
        stat_rows.append(f"chr1\t{100 + idx * 10}\tA\tG\t0|1\treg_{idx:03d}\t{ref_c}\t{alt_c}\t0\n")
    stat_tsv = tmp_path / "stat_threads.tsv"
    stat_tsv.write_text(
        "chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"
        + "".join(stat_rows),
        encoding="utf-8",
    )

    worker = "\n".join(
        [
            "import json, sys, wasp2_rust",
            "p = sys.argv[1]",
            "out = {}",
            "for m in ('single', 'linear'):",
            "    res = wasp2_rust.analyze_imbalance_run(p, region_col='region', method=m)",
            "    out[m] = sorted(res['results'], key=lambda r: r['region'])",
            "print(json.dumps(out, sort_keys=True))",
        ]
    )
    stat_by_threads: dict[int, str] = {}
    for t in (1, 2, 4):
        env = {**os.environ, "RAYON_NUM_THREADS": str(t)}
        proc = subprocess.run(
            [sys.executable, "-c", worker, str(stat_tsv)],
            check=True,
            capture_output=True,
            text=True,
            env=env,
        )
        stat_by_threads[t] = proc.stdout.strip()
        parsed = json.loads(stat_by_threads[t])
        _assert_finite_valid_results(parsed["single"])
        _assert_finite_valid_results(parsed["linear"])

    assert stat_by_threads[1] == stat_by_threads[2] == stat_by_threads[4]


# ---------------------------------------------------------------------------
# 4. Sweep-line VCF cluster windowing stress vs naive brute-force oracle
# ---------------------------------------------------------------------------


def test_indexed_window_expand_and_slice_matches_oracle() -> None:
    """Stress-test _indexed_window_expand_and_slice against naive O(N*M) oracle."""
    ci = _load_combinatorics_module()
    fn = ci._indexed_window_expand_and_slice

    # Edge cases: empty sites, empty spans, exact touches
    assert fn([], [(100, 200), (500, 600)], 1000, 50) == [(50, 250, []), (450, 650, [])]
    assert fn([{"pos0": 100, "alleles": ["A", "G"]}], [], 1000, 50) == []

    # Adversarial chained boundary-straddling deletions at win_hi0 + spanning deletion at win_lo0
    # Initial span [200, 300] with flank 50 -> win_lo0=150, win_hi0=350.
    # Left deletion [130, 165) pulls win_lo0 to 130.
    # Right chain: [340, 365) -> win_hi0=365; [360, 385) -> win_hi0=385; [380, 410) -> win_hi0=410!
    chained_sites = [
        {"pos0": 120, "alleles": ["A", "G"]},
        {"pos0": 130, "alleles": ["A" * 35, "A"]},  # [130, 165) straddles 150
        {"pos0": 140, "alleles": ["C", "T"]},  # interior to left deletion
        {"pos0": 250, "alleles": ["G", "A"]},
        {"pos0": 340, "alleles": ["T" * 25, "T"]},  # [340, 365) straddles 350
        {"pos0": 360, "alleles": ["C" * 25, "C"]},  # [360, 385) straddles 365
        {"pos0": 380, "alleles": ["G" * 30, "G"]},  # [380, 410) straddles 385
        {"pos0": 410, "alleles": ["A", "T"]},  # exact right boundary touch (excluded)
    ]
    chained_spans = [(200, 300)]
    got_chain = fn(chained_sites, chained_spans, 1000, 50)
    exp_chain = _naive_window_expand_and_slice(chained_sites, chained_spans, 1000, 50)
    assert got_chain == exp_chain
    assert got_chain[0][0] == 130
    assert got_chain[0][1] == 410
    assert [s["pos0"] for s in got_chain[0][2]] == [130, 140, 250, 340, 360, 380]

    # Seeded randomized trials including overlapping/boundary-straddling deletions & non-monotonic spans
    n_trials = 60 if _stress_scale() == "extended" else 20
    n_sites_per_trial = 900 if _stress_scale() == "extended" else 300
    rng = random.Random(20261220)

    for trial in range(n_trials):
        contig_len = 20_000
        sites: list[dict[str, Any]] = []
        pos = rng.randint(0, 20)
        for i in range(n_sites_per_trial):
            # Mix SNVs, medium deletions, and long deletions that can overlap downstream sites
            ref_len = rng.choice([1, 1, 1, 2, 5, 12, 20, 40])
            if pos + ref_len >= contig_len:
                break
            sites.append({"pos0": pos, "alleles": ["A" * ref_len, "A"], "id": i})
            # Occasionally step by less than ref_len to test overlapping deletions spanning SNVs
            step = rng.randint(1, 30) if (i % 5 != 0) else rng.randint(1, max(1, ref_len // 2))
            pos += step
        sites.sort(key=lambda s: (int(s["pos0"]), len(str(s["alleles"][0]))))

        n_spans = rng.randint(5, 25)
        spans: list[tuple[int, int]] = []
        for _ in range(n_spans):
            lo = rng.randint(0, contig_len - 200)
            hi = min(contig_len, lo + rng.randint(10, 600))
            spans.append((lo, hi))
        if trial % 2 == 0:
            spans.sort()

        flank = rng.choice([0, 25, 150, 600])
        got = fn(sites, spans, contig_len, flank)
        exp = _naive_window_expand_and_slice(sites, spans, contig_len, flank)
        assert got == exp, f"Sweep-line mismatch on trial {trial} (flank={flank})"


# ---------------------------------------------------------------------------
# 5. Bounded chunk-size invariance (windowing & focal-patch-v2 CSR matcher)
# ---------------------------------------------------------------------------


def test_bounded_chunk_size_invariance_windowing_and_patch_matcher() -> None:
    """Verify chunk-size invariance across batch sizes for sweep-line and Rust patch matcher."""
    ci = _load_combinatorics_module()
    fn = ci._indexed_window_expand_and_slice

    rng = random.Random(90909)
    contig_len = 50_000
    sites = []
    pos = 50
    for i in range(600):
        rlen = rng.choice([1, 1, 3, 10, 25])
        if pos + rlen >= contig_len:
            break
        sites.append({"pos0": pos, "alleles": ["A" * rlen, "A"], "id": i})
        pos += rng.randint(10, 90)
    spans = sorted((lo, lo + 300) for lo in range(200, contig_len - 500, 1100))

    full_win = fn(sites, spans, contig_len, 400)
    for batch_size in (1, 2, 5, 17, len(spans)):
        chunked: list[Any] = []
        for start in range(0, len(spans), batch_size):
            chunked.extend(fn(sites, spans[start : start + batch_size], contig_len, 400))
        assert chunked == full_win

    # Rust CSR patch matcher chunk-size & thread invariance
    seq_a = _make_deterministic_seq(900, seed=101)
    seq_b = _make_deterministic_seq(900, seed=202)
    contigs = [
        {
            "cluster_index": 0,
            "is_alt": True,
            "chrom": "chr1",
            "win_lo0": 1000,
            "focal_pos0": 1450,
            "ref_len": 1,
            "alt_len": 11,
            "cap_lo_rel": 420,
            "cap_hi_rel": 480,
            "coord_segments": [(0, 1000, False)],
            "seq": seq_a,
        },
        {
            "cluster_index": 1,
            "is_alt": True,
            "chrom": "chr2",
            "win_lo0": 2000,
            "focal_pos0": 2450,
            "ref_len": 1,
            "alt_len": 9,
            "cap_lo_rel": 420,
            "cap_hi_rel": 480,
            "coord_segments": [(0, 2000, False)],
            "seq": seq_b,
        },
    ]

    n_pairs = 120 if _stress_scale() == "extended" else 36
    pairs: list[tuple[str, str, str, int | None]] = []
    for i in range(n_pairs):
        qn = f"pair_{i:04d}"
        kind = i % 4
        if kind == 0:
            # Exact match on contig 0 spanning capture window
            r1 = seq_a[400:500]
            r2 = _rc_seq(seq_a[520:620])
        elif kind == 1:
            # 1-edit match on contig 1 (reverse orientation)
            r1_raw = seq_b[520:620]
            flip = "G" if r1_raw[25] != "G" else "C"
            r1 = _rc_seq(r1_raw[:25] + flip + r1_raw[26:])
            r2 = seq_b[400:500]
        elif kind == 2:
            # Exact match on contig 0 with s0_as score filter
            r1 = seq_a[410:510]
            r2 = _rc_seq(seq_a[540:640])
        else:
            # Random background read pair (should not rescue)
            r1 = _make_deterministic_seq(100, seed=5000 + i)
            r2 = _make_deterministic_seq(100, seed=9000 + i)
        s0_as = 80 if kind == 2 else None
        pairs.append((qn, r1, r2, s0_as))

    def _normalize_rescued(rescued_list: list[dict[str, Any]]) -> list[tuple[Any, ...]]:
        return sorted(
            (
                r["qname"],
                r["cluster_index"],
                r["chrom"],
                r["m1_pos0"],
                r["m1_delta_ins"],
                r["m2_pos0"],
                r["m2_delta_ins"],
                r["r1_rev"],
                r["min_pair_edits"],
            )
            for r in rescued_list
        )

    baseline = wasp2_rust.match_focal_patch_v2_csr_batch_py(contigs, pairs, 1)
    base_rescued = _normalize_rescued(baseline["rescued"])
    base_ambig = int(baseline["ambiguous_count"])
    assert len(base_rescued) > 0

    for threads in (2, 4):
        res_t = wasp2_rust.match_focal_patch_v2_csr_batch_py(contigs, pairs, threads)
        assert _normalize_rescued(res_t["rescued"]) == base_rescued
        assert int(res_t["ambiguous_count"]) == base_ambig

    for batch_size in (1, 2, 3, 7, 16, len(pairs)):
        merged_rescued: list[dict[str, Any]] = []
        merged_ambig = 0
        for start in range(0, len(pairs), batch_size):
            part = wasp2_rust.match_focal_patch_v2_csr_batch_py(
                contigs, pairs[start : start + batch_size], 2
            )
            merged_rescued.extend(part["rescued"])
            merged_ambig += int(part["ambiguous_count"])
        assert _normalize_rescued(merged_rescued) == base_rescued
        assert merged_ambig == base_ambig


# ---------------------------------------------------------------------------
# 6. Memory ceiling check using tracemalloc
# ---------------------------------------------------------------------------


def test_sweep_line_memory_ceiling_tracemalloc() -> None:
    """Prove sweep-line windowing stays within a generous linear Python memory ceiling."""
    ci = _load_combinatorics_module()
    fn = ci._indexed_window_expand_and_slice

    is_ext = _stress_scale() == "extended"
    n_sites = 60_000 if is_ext else 15_000
    n_spans = 1_200 if is_ext else 300
    ceiling_bytes = (256 if is_ext else 64) * 1024 * 1024

    contig_len = n_sites * 120
    sites = [{"pos0": i * 100, "alleles": ["A" * (1 + (i % 7)), "A"]} for i in range(n_sites)]
    stride = max(1000, contig_len // n_spans)
    spans = [(i * stride, min(contig_len, i * stride + 500)) for i in range(n_spans)]

    tracemalloc.start()
    try:
        tracemalloc.reset_peak()
        windows = fn(sites, spans, contig_len, 600)
        _current, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert len(windows) == len(spans)
    assert peak < ceiling_bytes, (
        f"Sweep-line peak traced memory {peak / (1024 * 1024):.2f} MiB exceeded "
        f"{ceiling_bytes / (1024 * 1024):.0f} MiB ceiling"
    )
    # Sanity-check window containment invariants on sampled output windows
    for win_lo0, win_hi0, in_win in windows[:: max(1, len(windows) // 25)]:
        for s in in_win:
            s_lo = int(s["pos0"])
            s_hi = s_lo + len(str(s["alleles"][0]))
            assert win_lo0 <= s_lo < s_hi <= win_hi0


# ---------------------------------------------------------------------------
# 7. Fail-closed combinatorics boundary guards
# ---------------------------------------------------------------------------


def test_combinatorics_boundary_guards_fail_closed() -> None:
    """Verify max-indel-len and capture-ratio inversion guards fail closed at boundaries."""
    ci = _load_combinatorics_module()

    assert ci.validate_max_indel_len(None) == ci.DEFAULT_MAX_INDEL_LEN
    assert ci.validate_max_indel_len(1) == 1
    assert ci.validate_max_indel_len(ci.MAX_SUPPORTED_INDEL_LEN) == ci.MAX_SUPPORTED_INDEL_LEN

    for bad_len in (-5, 0, ci.MAX_SUPPORTED_INDEL_LEN + 1, 100):
        with pytest.raises(ValueError, match="max-indel-len"):
            ci.validate_max_indel_len(bad_len)

    for theta in (0.0, 0.01, 0.25, 0.5, 0.75, 0.99, 1.0):
        for eta in (0.05, 0.5, 1.0, 2.0, 20.0):
            p_obs = ci.predict_observed_alt_fraction(theta, eta)
            assert 0.0 <= p_obs <= 1.0
            assert ci.invert_observed_alt_fraction(p_obs, eta) == pytest.approx(theta, abs=1e-12)

    for bad_theta in (-0.01, 1.01):
        with pytest.raises(ValueError):
            ci.predict_observed_alt_fraction(bad_theta, 1.0)
        with pytest.raises(ValueError):
            ci.invert_observed_alt_fraction(bad_theta, 1.0)

    for bad_eta in (-1.0, 0.0):
        with pytest.raises(ValueError):
            ci.predict_observed_alt_fraction(0.5, bad_eta)
        with pytest.raises(ValueError):
            ci.invert_observed_alt_fraction(0.5, bad_eta)
