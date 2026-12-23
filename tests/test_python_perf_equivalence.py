"""Bit-identical equivalence and edge-case tests for Python hot-path optimizations."""

from __future__ import annotations

import collections
import math

import numpy as np
import pandas as pd
import polars as pl
import pysam
import pytest
from scipy.sparse import csr_matrix
from scipy.stats import betabinom, chi2, false_discovery_control

from analysis.as_analysis import (
    RHO_EPSILON,
    beta_binomial_logpmf,
    clamp_rho,
    linear_model,
    opt_phased_new,
    opt_prob,
    opt_unphased_dp,
    single_model,
)
from analysis.as_analysis_sc import get_imbalance_per_group
from analysis.run_analysis_per_donor import _coerce_nonnegative_integer
from counting import count_alleles
from counting.count_alleles_sc import _sparse_from_counts
from wasp2.alt_projection import AltProjectionIndex, parse_decoy_label
from wasp2.combinatorics_indels import (
    _aligned_exon_blocks_with_clips,
    _decode_phred_bytes,
    _encode_phred_quals,
    _extract_bam_decoy_intervals,
    _has_interval_overlap_sorted,
    _interval_overlaps_sorted,
)


def _reference_beta_binomial_logpmf(k, n, alpha, beta):
    """Unoptimized reference formula matching pre-optimization beta_binomial_logpmf."""
    ref, depth = np.asarray(k), np.asarray(n)
    shape_a, shape_b = np.asarray(alpha, dtype=np.float64), np.asarray(beta, dtype=np.float64)
    with np.errstate(over="ignore"):
        large = (shape_a + shape_b >= 65536.0) | (depth >= 65535)
    if np.any(large):
        from wasp2_rust import stable_betabinom

        r, d, a, b, large = np.broadcast_arrays(ref, depth, shape_a, shape_b, large)
        use = large & (a > 0) & (b > 0) & np.isfinite(a) & np.isfinite(b) & (r >= 0) & (r <= d)
        if np.any(use):
            out = np.empty(r.shape, dtype=np.float64)
            out[use] = stable_betabinom(*(x[use].tolist() for x in (r, d, a, b)))
            if not np.all(use):
                out[~use] = _reference_ordinary(r[~use], d[~use], a[~use], b[~use], ref.ndim == 0)
            return out[()]
    return _reference_ordinary(ref, depth, shape_a, shape_b, ref.ndim == 0)


def _reference_ordinary(ref, depth, shape_a, shape_b, scalar):
    if not (
        ref.dtype == np.uint16
        and depth.dtype == np.uint16
        and np.all(depth < np.iinfo(np.uint16).max)
        and np.all(ref <= depth)
        and np.all(np.isfinite(shape_a) & (shape_a > 0))
        and np.all(np.isfinite(shape_b) & (shape_b > 0))
    ):
        return betabinom.logpmf(ref, depth, shape_a, shape_b)
    from wasp2_rust import compat_betaln

    ref, depth, shape_a, shape_b = np.broadcast_arrays(ref, depth, shape_a, shape_b)
    wide_ref, wide_depth = ref.astype(np.float64), depth.astype(np.float64)
    left = np.concatenate(
        [
            (wide_depth - wide_ref + 1).reshape(-1),
            (wide_ref + shape_a).reshape(-1),
            shape_a.reshape(-1),
        ]
    )
    right = np.concatenate(
        [
            (wide_ref + 1).reshape(-1),
            (wide_depth - wide_ref + shape_b).reshape(-1),
            shape_b.reshape(-1),
        ]
    )
    values = np.asarray(compat_betaln(left.tolist(), right.tolist()), dtype=np.float64)
    combinatorial_beta, numerator_beta, denominator_beta = values.reshape((3, *ref.shape))
    log_depth = np.log((depth.astype(np.uint32) + 1).astype(np.float32))
    if scalar:
        combinatorial = -log_depth.astype(np.float64) - combinatorial_beta
    else:
        combinatorial = (-log_depth - combinatorial_beta.astype(np.float32)).astype(np.float64)
    return combinatorial + numerator_beta - denominator_beta


@pytest.mark.unit
def test_clamp_rho_bit_identical_to_np_clip():
    for val in (-1.0, 0.0, 1e-12, RHO_EPSILON, 0.05, 0.5, 1.0 - 1e-12, 1.0, 2.5, float("nan")):
        got = clamp_rho(val)
        exp = float(np.clip(val, RHO_EPSILON, 1.0 - RHO_EPSILON))
        if math.isnan(exp):
            assert math.isnan(float(got))
        else:
            assert float(got) == exp

    arr = np.array([-0.1, 0.0, 0.02, 0.5, 1.0, 1.5, np.nan], dtype=np.float64)
    got_arr = clamp_rho(arr)
    exp_arr = np.clip(arr, RHO_EPSILON, 1.0 - RHO_EPSILON)
    assert np.array_equal(got_arr, exp_arr, equal_nan=True)


@pytest.mark.unit
def test_beta_binomial_logpmf_fast_paths_bit_identical():
    rng = np.random.default_rng(2026)

    # 1. Scalar uint16 fast path
    for k_i, n_i in [(0, 1), (0, 20), (10, 20), (20, 20), (500, 1000), (65534, 65534)]:
        for a, b in [(0.5, 0.5), (9.5, 9.5), (12.3, 4.7), (40000.0, 40000.0), (0.0, 1.0)]:
            got = beta_binomial_logpmf(np.uint16(k_i), np.uint16(n_i), a, b)
            exp = _reference_beta_binomial_logpmf(np.uint16(k_i), np.uint16(n_i), a, b)
            assert np.array_equal(np.asarray(got), np.asarray(exp), equal_nan=True)

    # 2. 1D uint16 array fast paths: len=1, len=7 (<=16), len=100 (>16)
    for size in (1, 7, 100):
        n_arr = rng.integers(1, 500, size=size, dtype=np.uint16)
        k_arr = rng.integers(0, n_arr + 1, dtype=np.uint16)
        for a, b in [(1.2, 3.4), (9.5, 9.5), (50000.0, 50000.0)]:
            got = beta_binomial_logpmf(k_arr, n_arr, a, b)
            exp = _reference_beta_binomial_logpmf(k_arr, n_arr, a, b)
            assert np.array_equal(got, exp, equal_nan=True)
        # 1D vector alpha/beta
        a_vec = rng.uniform(0.5, 50.0, size=size)
        b_vec = rng.uniform(0.5, 50.0, size=size)
        got_v = beta_binomial_logpmf(k_arr, n_arr, a_vec, b_vec)
        exp_v = _reference_beta_binomial_logpmf(k_arr, n_arr, a_vec, b_vec)
        assert np.array_equal(got_v, exp_v, equal_nan=True)

    # 3. Wide uint64 + invalid k > n fallback
    got_wide = beta_binomial_logpmf(
        np.array([10, 40000], dtype=np.uint64),
        np.array([20, 80000], dtype=np.uint64),
        9.5,
        9.5,
    )
    exp_wide = _reference_beta_binomial_logpmf(
        np.array([10, 40000], dtype=np.uint64),
        np.array([20, 80000], dtype=np.uint64),
        9.5,
        9.5,
    )
    assert np.array_equal(got_wide, exp_wide, equal_nan=True)


@pytest.mark.unit
def test_single_model_and_linear_model_and_sc_group_bit_identical():
    rng = np.random.default_rng(99)
    n_rows = 120
    rc = rng.integers(0, 40, size=n_rows, dtype=np.uint16)
    ac = rng.integers(0, 40, size=n_rows, dtype=np.uint16)
    # Ensure N >= 1
    ac = np.where((rc + ac) == 0, np.uint16(1), ac)
    nc = (rc + ac).astype(np.uint16)
    gt = rng.integers(0, 2, size=n_rows, dtype=np.uint8)
    regions = [f"reg_{i % 45}" for i in range(n_rows)]

    df = pd.DataFrame(
        {
            "chrom": "chr1",
            "pos": np.arange(1, n_rows + 1, dtype=np.uint32),
            "ref_count": rc,
            "alt_count": ac,
            "N": nc,
            "GT": gt,
            "region": regions,
        }
    )

    # Categorical path uses the original pandas groupby.apply, so comparing string vs Categorical
    # verifies our fast array grouping produces identical values to groupby.apply!
    for phased in (False, True):
        df_fast = df.copy()
        df_cat = df.copy()
        df_cat["region"] = pd.Categorical(
            df_cat["region"], categories=pd.unique(df_cat["region"]), ordered=False
        )
        res_fast = single_model(df_fast, "region", phased=phased)
        res_cat = single_model(df_cat, "region", phased=phased)
        assert list(res_fast["region"]) == list(res_cat["region"].astype(str))
        for col in ("null_ll", "alt_ll", "mu", "lrt", "pval"):
            assert np.array_equal(res_fast[col].to_numpy(), res_cat[col].to_numpy(), equal_nan=True)

        lin_fast = linear_model(df.copy(), "region", phased=phased)
        lin_cat = linear_model(df_cat.copy(), "region", phased=phased)
        for col in ("null_ll", "alt_ll", "mu", "lrt", "pval"):
            assert np.array_equal(lin_fast[col].to_numpy(), lin_cat[col].to_numpy(), equal_nan=True)

    # Single-cell get_imbalance_per_group vs direct per-region reference
    reg_dict = {f"s1_{i}": (i,) for i in range(40)}
    for j in range(20):
        reg_dict[f"s2_{j}"] = (40 + 2 * j, 40 + 2 * j + 1)
    disp = 0.07
    for gt_in in (None, gt):
        got_sc = get_imbalance_per_group(rc, nc, reg_dict, disp, gt_array=gt_in)
        # Recompute reference scalar loop
        exp_rows = []
        for reg, sl in reg_dict.items():
            rr = rc[sl,]
            rn = nc[sl,]
            nll = float(
                np.sum(
                    _reference_beta_binomial_logpmf(
                        rr, rn, 0.5 * (1 - disp) / disp, 0.5 * (1 - disp) / disp
                    )
                )
            )
            if len(sl) == 1:
                if 0 < rr[0] < rn[0]:
                    mu = float(rr[0]) / float(rn[0])
                    opt_ll = float(opt_prob(mu, disp, rr[0], rn[0]))
                else:
                    from scipy.optimize import minimize_scalar

                    res = minimize_scalar(
                        opt_prob, args=(disp, rr[0], rn[0]), method="bounded", bounds=(0, 1)
                    )
                    mu, opt_ll = float(res["x"]), float(res["fun"])
            elif gt_in is not None:
                from scipy.optimize import minimize_scalar

                rg = gt_in[sl,]
                if rg[0] > 0:
                    rg = 1 - rg
                res = minimize_scalar(
                    opt_phased_new, args=(disp, rr, rn, rg), method="bounded", bounds=(0, 1)
                )
                mu, opt_ll = float(res["x"]), float(res["fun"])
            else:
                from scipy.optimize import minimize_scalar

                res = minimize_scalar(
                    opt_unphased_dp,
                    args=(disp, rr[:1], rn[:1], rr[1:], rn[1:]),
                    method="bounded",
                    bounds=(0, 1),
                )
                mu, opt_ll = float(res["x"]), float(res["fun"])
            all_v = -1.0 * opt_ll
            pval = float(chi2.sf(-2.0 * (nll - all_v), 1))
            exp_rows.append((reg, len(sl), mu, nll, all_v, pval))
        exp_df = pd.DataFrame(
            exp_rows, columns=["region", "num_snps", "mu", "null_ll", "alt_ll", "pval"]
        )
        exp_df["fdr_pval"] = false_discovery_control(exp_df["pval"], method="bh")
        for col in ("num_snps", "mu", "null_ll", "alt_ll", "pval", "fdr_pval"):
            assert np.array_equal(got_sc[col].to_numpy(), exp_df[col].to_numpy(), equal_nan=True)


@pytest.mark.unit
def test_alt_projection_parsing_and_cigar_edge_cases(tmp_path):
    # parse_decoy_label edge cases
    assert parse_decoy_label("chr6_KI0001_alt:101-200") == ("chr6_KI0001_alt", 100, 200)
    assert parse_decoy_label("chr:with:colon_alt:1-1") == ("chr:with:colon_alt", 0, 1)
    for bad in (
        "",
        "no_colon",
        ":1-10",
        "chr1:10",
        "chr1:10-20-30",
        "chr1:0-10",
        "chr1:20-10",
        "chr1:-5-10",
        "chr1:a-b",
    ):
        assert parse_decoy_label(bad) is None

    # CIGAR validation & multi-block projection
    alt_sam = tmp_path / "test.alt"
    alt_sam.write_text(
        "@HD\tVN:1.6\n"
        "chr1_good_alt\t0\tchr1\t101\t60\t50M50=1I49M\t*\t0\t0\t*\t*\tNM:i:1\tMD:Z:149\n"
        "chr1_rev_alt\t16\tchr1\t201\t60\t100M\t*\t0\t0\t*\t*\n"
        "chr1_bad_n_alt\t0\tchr1\t101\t60\t50M10N50M\t*\t0\t0\t*\t*\n"
        "chr1_bad_zero_alt\t0\tchr1\t101\t60\t0M100M\t*\t0\t0\t*\t*\n"
        "chr1_bad_trail_alt\t0\tchr1\t101\t60\t100M5\t*\t0\t0\t*\t*\n"
        "chr1_bad_dblop_alt\t0\tchr1\t101\t60\t50MM50M\t*\t0\t0\t*\t*\n"
        "chr1_multihit_alt\t0\tchr1\t101\t60\t100M\t*\t0\t0\t*\t*\n"
        "chr1_multihit_alt\t0\tchr1\t301\t60\t100M\t*\t0\t0\t*\t*\n",
        encoding="utf-8",
    )
    clens = {
        "chr1": 10_000,
        "chr1_good_alt": 150,
        "chr1_rev_alt": 100,
        "chr1_bad_n_alt": 100,
        "chr1_bad_zero_alt": 100,
        "chr1_bad_trail_alt": 100,
        "chr1_bad_dblop_alt": 100,
        "chr1_multihit_alt": 100,
    }
    idx = AltProjectionIndex.from_alt_file(alt_sam, clens)
    assert idx.valid_alt_contig_count == 2
    assert idx.ambiguous_alt_contig_count == 5

    # Merged 50M50= block spans q [0, 100) -> ref [100, 200)
    proj, rsn = idx.project("chr1_good_alt", 10, 90)
    assert rsn == "projected" and proj is not None
    assert (proj.primary_chrom, proj.primary_start0, proj.primary_end0, proj.is_reverse) == (
        "chr1",
        110,
        190,
        False,
    )
    # Crossing the 1I gap fails closed
    proj_gap, rsn_gap = idx.project("chr1_good_alt", 95, 110)
    assert proj_gap is None and rsn_gap == "gapped_or_unprojected"


@pytest.mark.unit
def test_combinatorics_helpers_bit_identical():
    # Phred encode / decode round-trip and edge cases
    cases = [
        [],
        [0, 2, 20, 30, 41, 60, 93],
        [10, 93, 94, 120, 300],
    ]
    for q in cases:
        assert _encode_phred_quals(q, clamp_93=True) == "".join(
            chr(min(93, int(x)) + 33) for x in q
        )
        if all(x <= 93 for x in q):
            enc = _encode_phred_quals(q, clamp_93=False)
            assert enc == "".join(chr(int(x) + 33) for x in q)
            assert _decode_phred_bytes(enc.encode("ascii")) == q
    # Low-byte fallback (< 33)
    low_b = bytes([10, 33, 60])
    assert _decode_phred_bytes(low_b) == [b - 33 for b in low_b]

    # _has_interval_overlap_sorted matches bool(_interval_overlaps_sorted)
    ivs = [(i * 50, i * 50 + 25 + (i % 40), i) for i in range(200)]
    for q_lo in range(-10, 10_200, 17):
        for width in (0, 1, 15, 75):
            assert _has_interval_overlap_sorted(ivs, q_lo, q_lo + width) == bool(
                _interval_overlaps_sorted(ivs, q_lo, q_lo + width)
            )

    # _aligned_exon_blocks_with_clips across CIGAR shapes
    hdr = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 100_000}]}
    )
    cigar_cases = [
        ("150M", [(1000, 1150)], False),
        ("5S140M5S", [(995, 1145)], False),
        ("5S50M100N50M5S", [(995, 1050), (1150, 1205)], True),
        ("50M2I50M3D48M", [(1000, 1151)], False),
    ]
    for cig_s, exp_blks, exp_n in cigar_cases:
        seg = pysam.AlignedSegment(hdr)
        seg.query_name = "r1"
        seg.flag = 0
        seg.reference_id = 0
        seg.reference_start = 1000
        seg.cigarstring = cig_s
        seg.query_sequence = "A" * 150
        blks, has_n = _aligned_exon_blocks_with_clips(seg)
        assert blks == exp_blks and has_n == exp_n
        blks2, has_n2 = _aligned_exon_blocks_with_clips(seg, seg.cigartuples)
        assert blks2 == exp_blks and has_n2 == exp_n

    # _extract_bam_decoy_intervals with explicit en_9c1b matches default
    seg = pysam.AlignedSegment(hdr)
    seg.query_name = "r2"
    seg.flag = 0x1 | 0x2 | 0x40
    seg.reference_id = 0
    seg.reference_start = 1000
    seg.cigarstring = "150M"
    seg.query_sequence = "A" * 150
    seg.next_reference_id = 0
    seg.next_reference_start = 1200
    seg.set_tag("XA", "chr1,+50000,150M,1;")
    seg.set_tag("SA", "chr1,60000,-,150M,60,0;")
    cl = {
        "chrom": "chr1",
        "window_start0": 5000,
        "window_end0": 7000,
        "capture_lo0": 5800,
        "capture_hi0": 6200,
    }
    assert _extract_bam_decoy_intervals(seg, cl) == _extract_bam_decoy_intervals(
        seg, cl, en_9c1b=True
    )


@pytest.mark.unit
def test_counting_glue_and_sparse_from_counts_identical(monkeypatch):
    # make_count_df with multiple chromosomes, repeated positions across regions, and custom pos dtype
    df = pl.DataFrame(
        {
            "chrom": pl.Series(["chr2", "chr1", "chr2", "chr1"], dtype=pl.Categorical),
            "pos": pl.Series([200, 100, 200, 150], dtype=pl.Int64),
            "ref": pl.Series(["A", "C", "A", "G"], dtype=pl.Categorical),
            "alt": pl.Series(["G", "T", "G", "A"], dtype=pl.Categorical),
            "region": ["rA", "rB", "rC", "rD"],
        }
    )
    monkeypatch.setattr(count_alleles, "RUST_AVAILABLE", True)
    seen_chroms: list[str] = []

    def stub_counter(bam_file, chrom, snp_list, threads=None):
        seen_chroms.append(chrom)
        return [(chrom, pos, int(pos) % 17, int(pos) % 13, 0) for pos, _r, _a in snp_list]

    monkeypatch.setattr(count_alleles, "count_snp_alleles_rust", stub_counter)
    out = count_alleles.make_count_df("dummy.bam", df, use_rust=True)
    assert seen_chroms == ["chr2", "chr1"]
    assert out.schema["pos"] == pl.Int64
    assert out["ref_count"].to_list() == [200 % 17, 100 % 17, 200 % 17, 150 % 17]
    assert out["alt_count"].to_list() == [200 % 13, 100 % 13, 200 % 13, 150 % 13]

    # _sparse_from_counts bit-identical to reference
    counts: collections.defaultdict[tuple[int, int], int] = collections.defaultdict(int)
    for r, c, v in [(0, 1, 3), (2, 0, 5), (2, 4, 1), (4, 3, 9)]:
        counts[(r, c)] = v
    got_csr = _sparse_from_counts(counts, (5, 5))
    exp_csr = csr_matrix(
        (list(counts.values()), list(zip(*counts.keys()))), shape=(5, 5), dtype=np.uint64
    )
    assert got_csr.shape == exp_csr.shape and got_csr.dtype == np.uint64
    assert np.array_equal(got_csr.indptr, exp_csr.indptr)
    assert np.array_equal(got_csr.indices, exp_csr.indices)
    assert np.array_equal(got_csr.data, exp_csr.data)
    empty_csr = _sparse_from_counts(collections.defaultdict(int), (3, 4))
    assert empty_csr.shape == (3, 4) and empty_csr.nnz == 0 and empty_csr.dtype == np.uint64


@pytest.mark.unit
def test_coerce_nonnegative_integer_edge_cases():
    df = pd.DataFrame({"x": ["0", "42", str(2**32 - 1)]})
    _coerce_nonnegative_integer(df, "x", 2**32 - 1)
    assert df["x"].dtype == np.uint64
    assert df["x"].tolist() == [0, 42, 2**32 - 1]

    # Leading-zero > 18 digits still succeeds when numeric value <= maximum
    df_long_ok = pd.DataFrame({"x": ["0" * 25 + "7"]})
    _coerce_nonnegative_integer(df_long_ok, "x", 2**32 - 1)
    assert df_long_ok["x"].tolist() == [7]

    # Overflow > maximum (>18 digits and <=18 digits)
    for bad_overflow in (str(2**32), "9" * 30):
        with pytest.raises(ValueError, match="larger than"):
            _coerce_nonnegative_integer(pd.DataFrame({"x": [bad_overflow]}), "x", 2**32 - 1)

    # Non-ASCII digits and invalid formats rejected
    for bad_str in ("", "-1", "+1", " 5", "1.0", "²", "١٢"):
        with pytest.raises(ValueError, match="invalid integer"):
            _coerce_nonnegative_integer(pd.DataFrame({"x": [bad_str]}), "x", 2**32 - 1)
