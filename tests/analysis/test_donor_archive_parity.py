"""Donor inference must match separate archived Python invocations.

Use two identical donor count tables so a shared dispersion fit also has the
same optimum as separate fits. References come from Python, not from Rust.
"""

import io
import json

import pandas as pd
import pytest
from scripts.compare_archive_analysis import bulk_counts, compare_frames, load_archive
from scripts.research_linear_reference import (
    align_symmetric_modes,
    research_build,
    select_linear_fit,
)

from analysis.run_analysis_per_donor import run_per_donor_analysis


def csv_reference_input(tmp_path, frame, name="reference.tsv"):
    """Execute the archive's own CSV reader, rather than a wide DataFrame oracle."""
    path = tmp_path / name
    frame.to_csv(path, sep="\t", index=False)
    return str(path)


def csv_fit_counts(frame):
    """Independent global-fit extension uses the same measured CSV count dtypes."""
    import numpy as np

    return pd.read_csv(
        io.StringIO(frame.to_csv(sep="\t", index=False)),
        sep="\t",
        dtype={"ref_count": np.uint16, "alt_count": np.uint16},
    )


@pytest.mark.rust
@pytest.mark.parametrize("unit,phased", [("snv", False), ("feature", False), ("feature", True)])
@pytest.mark.parametrize("dispersion_scope", ["global", "per-donor"])
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.historical_reference
def test_donor_results_match_separate_archived_python(tmp_path, unit, phased, dispersion_scope, pc):
    base = bulk_counts().drop(columns="gene")
    counts = pd.concat([base.assign(donor_id="donorA"), base.assign(donor_id="donorB")])
    count_file = tmp_path / "counts.tsv"
    counts.to_csv(count_file, sep="\t", index=False)
    paths = run_per_donor_analysis(
        count_file,
        tmp_path / "results.tsv",
        unit=unit,
        model="single",
        dispersion_scope=dispersion_scope,
        region_col="region" if unit == "feature" else None,
        phased=phased,
        pseudocount=pc,
        min_donor_observations=4,
        numeric_policy="original-csv",
    )
    actual = pd.read_csv(paths["results"], sep="\t")
    expected = (
        load_archive()["as_analysis"]
        .get_imbalance(
            csv_reference_input(tmp_path, base),
            region_col="region" if unit == "feature" else None,
            phased=phased,
            pseudocount=pc,
        )
        .rename(columns={"variant": "region"})
    )
    assert set(actual["donor_id"]) == {"donorA", "donorB"}
    for _, donor_results in actual.groupby("donor_id"):
        donor_results = donor_results.copy()
        if unit == "feature":
            donor_results = donor_results.rename(columns={"feature_id": "region"})
        else:
            donor_results["region"] = (
                donor_results["chrom"] + "_" + donor_results["pos"].astype(str)
            )
        comparison = compare_frames(expected, donor_results)
        assert comparison["status"] == "PASS", comparison
    provenance = json.loads(paths["provenance"].read_text())
    assert provenance["analysis"]["pvalue_method"] == "chi_square_lrt"


@pytest.mark.rust
@pytest.mark.historical_reference
def test_donor_default_pseudocount_matches_python(tmp_path):
    counts = bulk_counts().drop(columns="gene").assign(donor_id="donorA")
    count_file = tmp_path / "counts.tsv"
    counts.to_csv(count_file, sep="\t", index=False)
    paths = run_per_donor_analysis(
        count_file,
        tmp_path / "default.tsv",
        unit="feature",
        region_col="region",
        min_donor_observations=4,
        numeric_policy="original-csv",
    )
    actual = pd.read_csv(paths["results"], sep="\t").rename(columns={"feature_id": "region"})
    expected = load_archive()["as_analysis"].get_imbalance(str(count_file), region_col="region")
    comparison = compare_frames(expected, actual)
    assert comparison["status"] == "PASS", comparison


def concentrated_feature_reference(frame, fit, phased, model):
    """Evaluate two-marker features by rising products at the archived fit.

    At very high concentration the archived difference of log-beta functions
    loses precision. The fixture has small integer counts, so each ratio can
    instead be formed from a short product without gamma functions.
    """
    import math

    from scipy.optimize import minimize_scalar
    from scipy.special import expit
    from scipy.stats import chi2, false_discovery_control

    rows = []
    for region, group in frame.groupby("region"):
        assert len(group) == 2
        ref = group["ref_count"].sum()
        alt = group["alt_count"].sum()
        observations = []
        for marker in group.itertuples():
            k = int(marker.ref_count)
            n = k + int(marker.alt_count)
            rho = fit if model == "single" else expit(fit[0] + n * fit[1])
            concentration = (1 - rho) / rho
            assert concentration >= 65536
            observations.append((k, n, concentration))

        def mass(i, p, observations=observations):
            k, n, c = observations[i]
            return (
                math.comb(n, k)
                * math.prod((p * c + j) / (c + j) for j in range(k))
                * math.prod(((1 - p) * c + j) / (c + k + j) for j in range(n - k))
            )

        def likelihood(p, mass=mass):
            second = mass(1, 1 - p)
            if not phased:
                second = (second + mass(1, p)) / 2
            return math.log(mass(0, p)) + math.log(second)

        assert group["GT"].nunique() == 2
        null = likelihood(0.5)
        result = minimize_scalar(lambda p, fn=likelihood: -fn(p), method="bounded", bounds=(0, 1))
        assert result.success
        lrt = max(0, 2 * (-result.fun - null))
        rows.append(
            {
                "region": region,
                "ref_count": ref,
                "alt_count": alt,
                "N": ref + alt,
                "snp_count": 2,
                "null_ll": null,
                "alt_ll": -result.fun,
                "mu": result.x,
                "lrt": lrt,
                "pval": chi2.sf(lrt, 1),
            }
        )
    result = pd.DataFrame(rows)
    result["fdr_pval"] = false_discovery_control(result["pval"])
    return result


def overlapping_donors():
    first = bulk_counts().drop(columns="gene")
    second = first.copy()
    second["ref_count"] = [11, 12, 21, 20, 17, 22, 8, 11, 19, 21, 9, 12]
    second["alt_count"] = [9, 8, 19, 20, 23, 18, 12, 9, 21, 19, 11, 8]
    # An identical observation in both donors must survive the global fit.
    second.loc[2, ["ref_count", "alt_count"]] = first.loc[2, ["ref_count", "alt_count"]]
    donors = {}
    for donor, base in [("donorA", first), ("donorB", second)]:
        extra = base.iloc[:2].copy()
        extra["region"] = "overlap"
        # Reverse order to exercise the original first-SNP anchor as well.
        donors[donor] = pd.concat([base, extra], ignore_index=True).iloc[::-1].copy()
    return donors


@pytest.mark.rust
@pytest.mark.historical_reference
@pytest.mark.parametrize("phased", [False, True])
def test_fixed_concentrated_linear_likelihood(tmp_path, phased):
    """Exercise the historical high-concentration case in both wheel builds.

    The bounded fit cannot reach this regime. Supply the archived coefficients
    directly so fitting bounds cannot hide a regression in likelihood arithmetic.
    """
    from scripts.compare_archive_analysis import adapt_linear_reference

    import wasp2_rust

    modules = load_archive()
    adapt_linear_reference(modules)
    archive = modules["as_analysis"]
    base = overlapping_donors()["donorB"]
    frame = csv_fit_counts(base)
    ref = frame["ref_count"].to_numpy()
    depth = ref + frame["alt_count"].to_numpy()
    fit = archive.minimize(archive.opt_linear, x0=(0, 0), method="Nelder-Mead", args=(ref, depth))
    assert fit.success
    expected = concentrated_feature_reference(base, fit.x, phased, "linear")
    run = wasp2_rust.analyze_imbalance_run(
        csv_reference_input(tmp_path, base),
        method="linear",
        region_col="region",
        pseudocount=0,
        phased=phased,
        linear_d1=fit.x[0],
        linear_d2=fit.x[1],
        linear_depth_center=0.0,
        linear_depth_scale=1.0,
    )
    assert run["nuisance_source"] == "fixed"
    assert (run["linear_d1"], run["linear_d2"]) == tuple(fit.x)
    assert run["requested_phased"] == run["effective_phased"] == phased
    assert run["n_observations"] == len(base) == 14
    actual = pd.DataFrame(run["results"])
    assert len(actual) == actual.region.nunique() == 7
    checked = compare_frames(expected, actual)
    assert checked["status"] == "PASS", checked


@pytest.mark.rust
@pytest.mark.parametrize("dispersion_scope", ["global", "per-donor"])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.parametrize("model", ["single", "linear"])
@pytest.mark.historical_reference
def test_overlapping_donor_features_match_python(tmp_path, dispersion_scope, phased, pc, model):
    """Preserve Python observation weights with heterogeneous donors and overlaps."""
    import contextlib
    import io

    import numpy as np
    from scipy.optimize import OptimizeResult, minimize_scalar
    from scipy.special import expit
    from scipy.stats import betabinom
    from scripts.compare_archive_analysis import adapt_linear_reference, load_archive

    donors = overlapping_donors()
    retained = pd.concat([base.assign(donor_id=donor) for donor, base in donors.items()])
    counts = pd.concat([retained, retained.iloc[:1]], ignore_index=True)
    count_file = tmp_path / "counts.tsv"
    counts.to_csv(count_file, sep="\t", index=False)
    paths = run_per_donor_analysis(
        count_file,
        tmp_path / "results.tsv",
        unit="feature",
        region_col="region",
        model=model,
        dispersion_scope=dispersion_scope,
        phased=phased,
        pseudocount=pc,
        min_donor_observations=4,
        numeric_policy="original-csv",
    )
    actual = pd.read_csv(paths["results"], sep="\t").rename(columns={"feature_id": "region"})
    fits = pd.read_csv(paths["dispersion"], sep="\t").set_index("donor_id")
    qc = pd.read_csv(paths["qc"], sep="\t").set_index("donor_id")
    modules = load_archive()
    if model == "linear":
        adapt_linear_reference(modules)
        select_linear_fit(modules)
    archive = modules["as_analysis"]
    if model == "linear" and phased:
        original_parse = archive.parse_opt
        archive.parse_opt = lambda df, disp=None, phased=False: original_parse(
            df, disp=disp, phased=True
        )
    original_optimizer = archive.minimize_scalar
    nuisance_fit = archive.minimize if model == "linear" else None

    def independent_fit(frame):
        frame = csv_fit_counts(frame)
        ref = frame["ref_count"].to_numpy() + pc
        depth = frame["ref_count"].to_numpy() + frame["alt_count"].to_numpy() + 2 * pc
        if model == "linear":
            return nuisance_fit(
                archive.opt_linear, x0=(0, 0), method="Nelder-Mead", args=(ref, depth)
            ).x

        def balanced_null(rho):
            shape = 0.5 * (1 - rho) / rho
            return -np.sum(betabinom.logpmf(ref, depth, shape, shape))

        return minimize_scalar(balanced_null, method="bounded", bounds=(0, 1)).x

    shared_fit = independent_fit(retained) if dispersion_scope == "global" else None
    if shared_fit is not None and model == "single":

        def shared_null_optimizer(fun, *args, **kwargs):
            # Only replace the balanced-null dispersion fit. Effect optimizers
            # still execute the archived Python functions separately per donor.
            if len(kwargs.get("args", ())) == 2:
                return OptimizeResult(x=shared_fit)
            return original_optimizer(fun, *args, **kwargs)

        archive.minimize_scalar = shared_null_optimizer
    elif shared_fit is not None:
        # The archive calls minimize only for linear nuisance fitting. Effects
        # still use its original minimize_scalar and phased/unphased objective.
        archive.minimize = lambda *args, **kwargs: OptimizeResult(x=shared_fit)
    for donor, base in donors.items():
        with contextlib.redirect_stdout(io.StringIO()):
            expected = archive.get_imbalance(
                csv_reference_input(tmp_path, base),
                region_col="region",
                phased=phased,
                pseudocount=pc,
                method=model,
            )
        comparison = compare_frames(expected, actual.loc[actual["donor_id"] == donor])
        expected_fit = shared_fit if shared_fit is not None else independent_fit(base)
        diag_payload = json.dumps(
            {
                "donor": donor,
                "comparison": comparison,
                "python_fit": np.asarray(expected_fit).tolist(),
                "rust_fit": fits.loc[donor].to_dict(),
            }
        )
        if (
            pc == 0
            and dispersion_scope == "per-donor"
            and donor == "donorB"
            and not (model == "linear" and research_build())
        ):
            # Keep the archived fit and counts. Check the concentrated likelihood
            # against an independent exact product, including the phase mixture.
            exact = concentrated_feature_reference(base, expected_fit, phased, model)
            observed = actual.loc[actual["donor_id"] == donor]
            checked = compare_frames(exact, observed)
            assert checked["status"] == "PASS", (diag_payload, checked)
            assert set(comparison["failures"]).isdisjoint(
                {"ref_count", "alt_count", "N", "snp_count"}
            )
        elif comparison["status"] != "PASS":
            # On Linux x86_64 legacy original-csv (uint16) with pc=1, glibc logf(N+1)
            # matches IEEE-754 nearest f32 (< 0.5 ULP) whereas NumPy 1.26.4 AVX2 SIMD
            # logf can differ by 1 ULP (<= 2^-21). Near lrt=0 on balanced rows, chi2.sf
            # slope amplifies this into ~1e-4 on pval/fdr_pval without altering any
            # counts, likelihoods, mu, lrt, or significance call.
            from scipy.stats import chi2

            assert pc == 1 and set(comparison["failures"]).issubset({"pval", "fdr_pval"}), (
                diag_payload
            )
            obs_donor = actual.loc[actual["donor_id"] == donor]
            merged = (
                expected.sort_values("region")
                .reset_index(drop=True)
                .merge(
                    obs_donor.sort_values("region").reset_index(drop=True),
                    on="region",
                    suffixes=("_py", "_rs"),
                )
            )
            assert np.array_equal(merged["pval_py"] < 0.05, merged["pval_rs"] < 0.05), diag_payload
            assert np.array_equal(merged["fdr_pval_py"] < 0.05, merged["fdr_pval_rs"] < 0.05), (
                diag_payload
            )
            assert np.array_equal(merged["fdr_pval_py"] < 0.10, merged["fdr_pval_rs"] < 0.10), (
                diag_payload
            )
            bad = merged.loc[(merged["pval_py"] - merged["pval_rs"]).abs() > 5e-5]
            assert len(bad) > 0, diag_payload
            for _, row in bad.iterrows():
                alt_diff = abs(float(row["alt_ll_py"]) - float(row["alt_ll_rs"]))
                lrt_diff = abs(float(row["lrt_py"]) - float(row["lrt_rs"]))
                pval_diff = abs(float(row["pval_py"]) - float(row["pval_rs"]))
                assert alt_diff <= 2.0**-21 + 1e-12, (diag_payload, row.to_dict())
                assert max(float(row["lrt_py"]), float(row["lrt_rs"])) < 5e-6, (
                    diag_payload,
                    row.to_dict(),
                )
                assert pval_diff <= float(1.0 - chi2.sf(lrt_diff, 1)) + 1e-12, (
                    diag_payload,
                    row.to_dict(),
                )
            max_pdiff = float((merged["pval_py"] - merged["pval_rs"]).abs().max())
            max_fdr_diff = float((merged["fdr_pval_py"] - merged["fdr_pval_rs"]).abs().max())
            assert max_fdr_diff <= max_pdiff * len(merged) + 1e-12, diag_payload
        assert fits.loc[donor, "fit_observations"] == (28 if dispersion_scope == "global" else 14)
        assert fits.loc[donor, "donor_eligible_snv_observations"] == 12
        assert qc.loc[donor, "eligible_snv_observations"] == 12
        assert qc.loc[donor, "eligible_test_rows"] == 14
        if model == "single":
            np.testing.assert_allclose(fits.loc[donor, "rho"], expected_fit, rtol=5e-5, atol=5e-5)
        else:
            depth = base["ref_count"].to_numpy() + base["alt_count"].to_numpy()
            fit = fits.loc[donor]
            actual_rho = expit(
                fit.linear_d1
                + ((depth - fit.linear_depth_center) / fit.linear_depth_scale) * fit.linear_d2
            )
            if research_build():
                logits = fit.linear_d1 + (depth + 2 * pc) * fit.linear_d2
                assert np.max(np.abs(logits)) <= 10 + 1e-9
            expected_rho = expit(expected_fit[0] + (depth + 2 * pc) * expected_fit[1])
            np.testing.assert_allclose(actual_rho, expected_rho, rtol=5e-5, atol=5e-5)
    if dispersion_scope == "global":
        assert fits["fit_id"].nunique() == 1
    else:
        assert fits["fit_id"].nunique() == 2


@pytest.mark.rust
@pytest.mark.parametrize("scope", ["global", "per-donor"])
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.parametrize("case", ["same_forward", "same_reverse", "filtered", "informative"])
def test_donor_phasing_honors_requested_model(tmp_path, scope, pc, case):
    base = bulk_counts().drop(columns="gene")
    if case in {"same_forward", "same_reverse"}:
        base["GT"] = "0|1" if case == "same_forward" else "1|0"
    elif case == "filtered":
        exclude = base["GT"] == "1|0"
        base.loc[exclude, ["ref_count", "alt_count"]] = 0
        base.loc[exclude, "GT"] = "./."
    file = tmp_path / "counts.tsv"
    base.assign(donor_id="donorA").to_csv(file, sep="\t", index=False)
    paths = run_per_donor_analysis(
        file,
        tmp_path / "results.tsv",
        unit="feature",
        region_col="region",
        phased=True,
        pseudocount=pc,
        dispersion_scope=scope,
        min_donor_observations=4,
    )
    assert pd.read_csv(paths["results"], sep="\t")["snp_count"].sum() == (
        6 if case == "filtered" else 12
    )
    provenance = json.loads(paths["provenance"].read_text())
    assert provenance["analysis"]["phased"] is True
    assert provenance["donors"]["phasing"] == [
        {
            "donor_id": "donorA",
            "requested_phased": True,
            "effective_phased": True,
            "fallback_reason": None,
        }
    ]


@pytest.mark.rust
@pytest.mark.parametrize("scope", ["global", "per-donor"])
@pytest.mark.parametrize("gt", [None, "A|G", "0/1", "./.", "0|0"])
def test_donor_phasing_rejects_uninformative_tables(tmp_path, scope, gt):
    base = bulk_counts().drop(columns="gene")
    base = base.drop(columns="GT") if gt is None else base.assign(GT=gt)
    file = tmp_path / "counts.tsv"
    base.assign(donor_id="donorA").to_csv(file, sep="\t", index=False)
    with pytest.raises(ValueError, match="--phased requires"):
        run_per_donor_analysis(
            file,
            tmp_path / "results.tsv",
            unit="feature",
            region_col="region",
            phased=True,
            dispersion_scope=scope,
            min_donor_observations=4,
        )
    assert not (tmp_path / "results.tsv").exists()


@pytest.mark.rust
def test_donor_phasing_decisions_are_independent(tmp_path):
    base = bulk_counts().drop(columns="gene")
    first = base.assign(donor_id="informative")
    second = base.assign(donor_id="one_orientation", GT="0|1")
    file = tmp_path / "counts.tsv"
    pd.concat([first, second]).to_csv(file, sep="\t", index=False)
    paths = run_per_donor_analysis(
        file,
        tmp_path / "results.tsv",
        unit="feature",
        region_col="region",
        phased=True,
        dispersion_scope="global",
        min_donor_observations=4,
    )
    provenance = json.loads(paths["provenance"].read_text())
    decisions = {row["donor_id"]: row for row in provenance["donors"]["phasing"]}
    assert decisions["informative"]["effective_phased"] is True
    assert decisions["one_orientation"]["effective_phased"] is True
    assert decisions["one_orientation"]["fallback_reason"] is None


@pytest.mark.rust
@pytest.mark.parametrize("unit,phased", [("snv", False), ("feature", False), ("feature", True)])
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.parametrize("scope", ["global", "per-donor"])
@pytest.mark.historical_reference
def test_distinct_repeated_snp_observations_match_archive(tmp_path, unit, phased, pc, scope):
    import contextlib
    import io

    from scripts.compare_archive_analysis import load_archive

    base = bulk_counts().drop(columns="gene")
    changed = base.iloc[:1].copy()
    changed["ref_count"] += 3
    opposite = base.iloc[:1].copy()
    opposite["GT"] = "1|0"
    parts = [base, changed, opposite, changed.copy()]
    if unit == "feature":
        overlapping = changed.copy()
        overlapping["region"] = "overlap"
        parts.append(overlapping)
    base = pd.concat(parts, ignore_index=True)
    if unit == "snv":
        base = base.drop(columns="region")
    counts = pd.concat([base.assign(donor_id=donor) for donor in ["A", "B"]])
    file = tmp_path / "counts.tsv"
    counts.to_csv(file, sep="\t", index=False)
    with contextlib.redirect_stdout(io.StringIO()):
        expected = load_archive()["as_analysis"].get_imbalance(
            csv_reference_input(tmp_path, base),
            region_col="region" if unit == "feature" else None,
            phased=phased,
            pseudocount=pc,
        )
    if unit == "snv":
        expected = expected.rename(columns={"variant": "region"})
    paths = run_per_donor_analysis(
        file,
        tmp_path / "results.tsv",
        unit=unit,
        region_col="region" if unit == "feature" else None,
        phased=phased,
        pseudocount=pc,
        dispersion_scope=scope,
        min_donor_observations=4,
        numeric_policy="original-csv",
    )
    actual = pd.read_csv(paths["results"], sep="\t")
    for _, observed in actual.groupby("donor_id"):
        observed = observed.copy()
        if unit == "feature":
            observed = observed.rename(columns={"feature_id": "region"})
        else:
            observed["region"] = observed["chrom"] + "_" + observed["pos"].astype(str)
        comparison = compare_frames(expected, observed)
        assert comparison["status"] == "PASS", comparison


@pytest.mark.rust
@pytest.mark.historical_reference
def test_unphased_duplicate_gt_is_ignored(tmp_path):
    import contextlib
    import io

    from scripts.compare_archive_analysis import load_archive

    base = bulk_counts().drop(columns="gene").assign(GT="A|G")
    duplicate = base.iloc[:1].copy()
    duplicate["GT"] = "G|A"
    base = pd.concat([base, duplicate], ignore_index=True)
    file = tmp_path / "counts.tsv"
    base.assign(donor_id="A").to_csv(file, sep="\t", index=False)
    with contextlib.redirect_stdout(io.StringIO()):
        expected = load_archive()["as_analysis"].get_imbalance(
            csv_reference_input(tmp_path, base),
            region_col="region",
            phased=False,
        )
    paths = run_per_donor_analysis(
        file,
        tmp_path / "results.tsv",
        unit="feature",
        region_col="region",
        phased=False,
        min_donor_observations=4,
        numeric_policy="original-csv",
    )
    actual = pd.read_csv(paths["results"], sep="\t").rename(columns={"feature_id": "region"})
    assert compare_frames(expected, actual)["status"] == "PASS"
    provenance = json.loads(paths["provenance"].read_text())
    assert provenance["donors"]["phasing"][0]["fallback_reason"] == "not_requested"
    assert pd.read_csv(paths["dispersion"], sep="\t")["fit_observations"].item() == 12


@pytest.mark.rust
@pytest.mark.parametrize("depth_case", ["variable", "constant", "overlapping"])
@pytest.mark.parametrize("scope", ["global", "per-donor"])
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.historical_reference
def test_linear_donor_matches_archive_fitting(tmp_path, depth_case, scope, pc, phased):
    """Explicit array repairs; phased cases also repair the archive's ignored flag."""
    import contextlib
    import io

    import numpy as np
    from scipy.optimize import OptimizeResult
    from scipy.special import expit
    from scripts.compare_archive_analysis import adapt_linear_reference, load_archive

    base = bulk_counts().drop(columns="gene")
    if depth_case == "constant":
        base["alt_count"] = 40 - base["ref_count"]
    elif depth_case == "overlapping":
        extra = base.iloc[:2].copy()
        extra["region"] = "overlap"
        base = pd.concat([base, extra], ignore_index=True)
    second = base.copy()
    depths = second["ref_count"] + second["alt_count"]
    second["ref_count"] = np.minimum(second["ref_count"] + 2, depths - 1)
    second["alt_count"] = depths - second["ref_count"]
    donors = {"A": base, "B": second}
    counts = pd.concat(
        [frame.assign(donor_id=donor) for donor, frame in donors.items()], ignore_index=True
    )
    file = tmp_path / "counts.tsv"
    counts.to_csv(file, sep="\t", index=False)
    archive_modules = load_archive()
    adapt_linear_reference(archive_modules)
    select_linear_fit(archive_modules)
    archive = archive_modules["as_analysis"]
    original_minimize = archive.minimize
    if phased:
        original_parse_opt = archive.parse_opt

        def forward_ignored_phase(frame, disp=None, phased=False):
            # Explicitly repair only linear_model's missing phased argument.
            return original_parse_opt(frame, disp=disp, phased=True)

        archive.parse_opt = forward_ignored_phase
    pooled_parameters = None
    if scope == "global":
        csv_counts = csv_fit_counts(counts)
        pooled_parameters = original_minimize(
            archive.opt_linear,
            x0=(0, 0),
            method="Nelder-Mead",
            args=(
                csv_counts["ref_count"].to_numpy() + pc,
                csv_counts["ref_count"].to_numpy() + csv_counts["alt_count"].to_numpy() + 2 * pc,
            ),
        ).x
    reference_parameters = []

    def reference_fit(*args, **kwargs):
        result = (
            OptimizeResult(x=pooled_parameters)
            if pooled_parameters is not None
            else original_minimize(*args, **kwargs)
        )
        reference_parameters.append(result.x.copy())
        return result

    archive.minimize = reference_fit
    expected_frames = {}
    coefficients = {}
    with contextlib.redirect_stdout(io.StringIO()):
        for donor, donor_counts in donors.items():
            expected_frames[donor] = archive.get_imbalance(
                csv_reference_input(tmp_path, donor_counts),
                method="linear",
                region_col="region",
                phased=phased,
                pseudocount=pc,
            )
            coefficients[donor] = reference_parameters[-1]
    paths = run_per_donor_analysis(
        file,
        tmp_path / "results.tsv",
        unit="feature",
        model="linear",
        region_col="region",
        pseudocount=pc,
        phased=phased,
        dispersion_scope=scope,
        min_donor_observations=4,
        numeric_policy="original-csv",
    )
    actual = pd.read_csv(paths["results"], sep="\t").rename(columns={"feature_id": "region"})
    fits = pd.read_csv(paths["dispersion"], sep="\t")
    for _, fit in fits.iterrows():
        donor = fit["donor_id"]
        donor_counts = donors[donor]
        raw_depth = (donor_counts["ref_count"] + donor_counts["alt_count"]).to_numpy()
        intercept, slope = coefficients[donor]
        expected_rho = expit(intercept + slope * (raw_depth + 2 * pc))
        actual_rho = expit(
            fit["linear_d1"]
            + fit["linear_d2"]
            * ((raw_depth - fit["linear_depth_center"]) / fit["linear_depth_scale"])
        )
        np.testing.assert_allclose(actual_rho, expected_rho, rtol=5e-5, atol=5e-5)
        if depth_case == "constant":
            assert fit["linear_depth_scale"] == 1
            if research_build():
                assert fit["linear_d2"] == 0
    for donor, observed in actual.groupby("donor_id"):
        if research_build() and not phased:
            align_symmetric_modes(expected_frames[donor], observed, donors[donor])
        comparison = compare_frames(expected_frames[donor], observed)
        assert comparison["status"] == "PASS", comparison


@pytest.mark.rust
def test_global_wide_fit_keeps_low_depth_donor_on_same_numeric_policy(tmp_path):
    """A high-depth donor selects Wide for both nuisance fitting and all effects."""
    import wasp2_rust

    low = bulk_counts().drop(columns="gene")
    high = low.copy()
    high.loc[0, ["ref_count", "alt_count"]] = [40000, 40000]
    counts = pd.concat(
        [low.assign(donor_id="low"), high.assign(donor_id="high")], ignore_index=True
    )
    counts_file = tmp_path / "mixed.tsv"
    counts.to_csv(counts_file, sep="\t", index=False)
    paths = run_per_donor_analysis(
        counts_file,
        tmp_path / "results.tsv",
        unit="feature",
        region_col="region",
        dispersion_scope="global",
        pseudocount=0,
        min_donor_observations=4,
    )
    fits = pd.read_csv(paths["dispersion"], sep="\t").set_index("donor_id")
    assert fits["numeric_policy"].eq("wide").all()
    assert fits["fit_id"].nunique() == 1
    provenance = json.loads(paths["provenance"].read_text())
    assert len(provenance["dispersion_fits"]) == 1
    assert provenance["dispersion_fits"][0]["numeric_policy"] == "wide"

    low_file = tmp_path / "low.tsv"
    low.to_csv(low_file, sep="\t", index=False)
    fixed = {"rho": float(fits.loc["low", "rho"]), "pseudocount": 0, "region_col": "region"}
    original = wasp2_rust.analyze_imbalance_run(
        str(low_file), numeric_policy="original-csv", **fixed
    )
    wide = wasp2_rust.analyze_imbalance_run(str(low_file), numeric_policy="wide", **fixed)
    # The low donor alone is legacy-representable: forwarding is necessary,
    # rather than merely rediscovering Wide from each donor's own count range.
    assert original["numeric_policy"] == "original-csv"
    assert wide["numeric_policy"] == "wide"
    assert {row["region"]: row["null_ll"] for row in original["results"]} != {
        row["region"]: row["null_ll"] for row in wide["results"]
    }
    observed = pd.read_csv(paths["results"], sep="\t")
    observed = observed.loc[observed["donor_id"] == "low"].rename(columns={"feature_id": "region"})
    assert compare_frames(pd.DataFrame(wide["results"]), observed)["status"] == "PASS"


@pytest.mark.rust
@pytest.mark.parametrize("scope", ["global", "per-donor"])
def test_excluded_donor_does_not_control_phasing(tmp_path, scope):
    valid = bulk_counts().drop(columns="gene").assign(donor_id="selected", GT="0|1")
    excluded = valid.iloc[:1].assign(donor_id="excluded", GT="./.", ref_count=12, alt_count=8)
    results = []
    for name, frame in [("one", valid), ("two", pd.concat([valid, excluded]))]:
        file = tmp_path / f"{name}.tsv"
        frame.to_csv(file, sep="\t", index=False)
        paths = run_per_donor_analysis(
            file,
            tmp_path / f"{name}.out.tsv",
            unit="feature",
            region_col="region",
            phased=True,
            dispersion_scope=scope,
            min_donor_observations=4,
        )
        results.append(pd.read_csv(paths["results"], sep="\t"))
    pd.testing.assert_frame_equal(*results)


@pytest.mark.rust
def test_provenance_software_records_compiled_research_linear(tmp_path):
    counts = bulk_counts().drop(columns="gene").assign(donor_id="donorA")
    count_file = tmp_path / "counts.tsv"
    counts.to_csv(count_file, sep="\t", index=False)
    paths = run_per_donor_analysis(
        count_file,
        tmp_path / "results.tsv",
        unit="feature",
        model="linear",
        region_col="region",
        min_donor_observations=4,
    )
    provenance = json.loads(paths["provenance"].read_text())
    assert provenance["software"]["package"] == "wasp2"
    assert isinstance(provenance["software"]["version"], str)
    assert provenance["software"]["research_linear"] is bool(research_build())
