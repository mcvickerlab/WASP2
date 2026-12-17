"""Seeded public properties. Preserve confirmed minimized examples with @example."""

import math
from decimal import localcontext
from pathlib import Path
from tempfile import TemporaryDirectory

import pytest
from hypothesis import given, seed, settings
from hypothesis import strategies as st

import wasp2_rust
from tests.analysis.test_inference_invariants import independent_bh, probability
from tests.counting.test_snv_mates import _write_bam


@seed(501)
@settings(max_examples=500, database=None, deadline=None, print_blob=True)
@given(
    fragments=st.lists(
        st.tuples(
            st.sampled_from(["A", "G", None]),
            st.sampled_from(["A", "G", None]),
            st.sampled_from(["A", "G", None]),
            st.sampled_from(["A", "G", None]),
        ),
        min_size=1,
        max_size=6,
    ),
)
def test_fragment_votes(fragments):
    # Each fragment name appears in two cells. None is a low-quality
    # observation. Count exactly one vote iff the usable bases form a singleton.
    expected = [[0, 0], [0, 0]]
    rows = []
    for index, bases in enumerate(fragments):
        for cell, pair in enumerate((bases[:2], bases[2:])):
            usable = set(pair) - {None}
            if len(usable) == 1:
                expected[cell]["AG".index(usable.pop())] += 1
            for flag, base in zip((65, 129), pair, strict=True):
                rows.append((str(index), cell, flag, base or "A", 35 if base else 2))

    for labels, order in [(("A", "B"), rows), (("X", "Y"), rows), (("A", "B"), rows[::-1])]:
        with TemporaryDirectory() as root:
            bam = _write_bam(Path(root), [(q, labels[c], f, b, v) for q, c, f, b, v in order])
            counter = wasp2_rust.BamCounterSC(bam)
            cells = {label: i for i, label in enumerate(labels)}
            for threads in (1, 4):
                for ref, alt in ("AG", "GA"):
                    sites = [(0, "chr1", 101, ref, alt)]
                    observed = counter.count_bc_alleles(sites, cells, 10, threads)
                    assert sorted(observed) == [
                        (0, cell, counts["AG".index(ref)], counts["AG".index(alt)], 0)
                        for cell, counts in enumerate(expected)
                        if sum(counts)
                    ]


@seed(1001)
@settings(max_examples=1000, database=None, deadline=None, print_blob=True)
@given(
    counts=st.lists(st.tuples(st.integers(5, 40), st.integers(5, 40)), min_size=2, max_size=6),
    pc=st.integers(0, 2),
    rho=st.sampled_from([0.02, 0.15, 0.5]),
)
def test_fixed_dispersion_statistics(counts, pc, rho):
    # Each region has a single site. Depth is always >=10 before augmentation.
    # The oracle uses rising factorials, the chi-square tail and the BH definition.
    with TemporaryDirectory() as root:
        path = Path(root) / "counts.tsv"
        forward = None
        for reverse in (False, True):
            rows = [
                f"chr1\t{i + 1}\tA\tG\tr{i}\t{ref}\t{alt}\n" for i, (ref, alt) in enumerate(counts)
            ]
            path.write_text(
                "chrom\tpos\tref\talt\tregion\tref_count\talt_count\n"
                + "".join(rows[::-1] if reverse else rows)
            )
            result = wasp2_rust.analyze_imbalance_run(
                str(path), region_col="region", pseudocount=pc, rho=rho, numeric_policy="wide"
            )
            observed = sorted(result["results"], key=lambda row: row["region"])
            assert [r["region"] for r in observed] == [f"r{i}" for i in range(len(counts))]
            pvalues = [r["pval"] for r in observed]
            qvalues = [r["fdr_pval"] for r in observed]
            assert all(0 <= p <= 1 for p in pvalues + qvalues)
            assert qvalues == pytest.approx(independent_bh(pvalues), abs=1e-12, rel=1e-12)
            if reverse:
                assert observed == forward
                continue
            forward = observed
            with localcontext() as ctx:
                ctx.prec = 70
                for r, (ref, alt) in zip(observed, counts, strict=True):
                    k, n = ref + pc, ref + alt + 2 * pc
                    null = float(probability(k, n, 0.5, rho).ln())
                    alternative = float(probability(k, n, r["mu"], rho).ln())
                    assert r["null_ll"] == pytest.approx(null, abs=5e-5, rel=5e-5)
                    assert r["alt_ll"] == pytest.approx(alternative, abs=5e-5, rel=5e-5)
                    assert r["pval"] == pytest.approx(
                        math.erfc(math.sqrt(max(0, r["alt_ll"] - r["null_ll"]))),
                        abs=1e-12,
                        rel=1e-10,
                    )


@pytest.mark.parametrize("unit,region_col", [("snv", None), ("feature", "region")])
def test_per_donor_order(tmp_path, unit, region_col):
    import pandas as pd

    from analysis.run_analysis_per_donor import run_per_donor_analysis
    from tests.analysis.test_donor_local_statistics import _statistical_counts

    counts = _statistical_counts()
    outputs = []
    for index, ascending in enumerate((True, False)):
        # Keep each donor's anchor SNP fixed when reordering whole donor blocks.
        path = tmp_path / f"counts-{index}.tsv"
        counts.sort_values("donor_id", ascending=ascending, kind="stable").to_csv(
            path, sep="\t", index=False
        )
        paths = run_per_donor_analysis(
            path,
            tmp_path / f"result-{index}.tsv",
            unit=unit,
            model="single",
            dispersion_scope="per-donor",
            region_col=region_col,
            phased=False,
            min_count=0,
            pseudocount=0,
            min_donor_observations=4,
        )
        results = pd.read_csv(paths["results"], sep="\t")
        assert set(results.donor_id) == {"donor_a", "donor_b"}
        outputs.append(results.sort_values(["donor_id", f"{unit}_id"]).reset_index(drop=True))
    pd.testing.assert_frame_equal(*outputs, check_exact=True)


def test_unrelated_site_cannot_consume_a_vote(tmp_path):
    path = _write_bam(tmp_path, [("pair", "A", 65, "G", 35), ("pair", "A", 129, "G", 35)])
    counter = wasp2_rust.BamCounterSC(path)
    focal = (0, "chr1", 101, "A", "G")
    far = (1, "chr1", 501, "G", "C")
    for sites in ([focal], [focal, far], [far, focal], [focal]):
        assert counter.count_bc_alleles(sites, {"A": 0}, 10, 1) == [(0, 0, 0, 1, 0)]
