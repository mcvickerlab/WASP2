"""Production-code parity with outputs frozen from unmodified Python 41354fc.

Frozen fixtures are independent of Rust. Live reference tests also require the
pinned archived git objects.
These tests cover statistical compatibility on synthetic counts, not calibration.
"""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scripts.compare_archive_analysis import (
    adapt_linear_reference,
    bulk_counts,
    compare_frames,
    load_archive,
    single_cell_counts,
)
from scripts.research_linear_reference import select_linear_fit
from typer.testing import CliRunner

from analysis.as_analysis_sc import get_imbalance_sc
from analysis.compare_ai import get_compared_imbalance, get_compared_imbalance_diff_snps
from analysis.run_analysis import run_ai_analysis
from analysis.run_analysis_sc import process_adata_inputs

REFERENCE = json.loads(
    (Path(__file__).parent / "fixtures/archive_python_reference.json").read_text()
)


@pytest.mark.parametrize("scenario", ["base", "overlap", "zeros", "unequal_depth"])
@pytest.mark.parametrize("mode", ["single", "shared", "different"])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.parametrize("min_count", [0, 10, 20])
@pytest.mark.historical_reference
def test_live_single_cell_archive_matrix(scenario, mode, phased, pc, min_count):
    from scipy.sparse import csr_matrix

    historical = single_cell_counts()
    if scenario == "overlap":
        historical.uns["feature"] = pd.concat(
            [historical.uns["feature"], pd.DataFrame({"index": [0, 1], "region": ["overlap"] * 2})],
            ignore_index=True,
        )
    elif scenario in ["zeros", "unequal_depth"]:
        for layer in ["ref", "alt"]:
            values = historical.layers[layer].toarray()
            if scenario == "zeros":
                values[0, :] = 0
            else:
                values[:, 2:] *= 4
            historical.layers[layer] = csr_matrix(values)
    # Counts fit the original UInt16 numerical domain: compare untouched Python.
    archive = load_archive()
    reference = {
        "single": archive["as_analysis_sc"].get_imbalance_sc,
        "shared": archive["compare_ai"].get_compared_imbalance,
        "different": archive["compare_ai"].get_compared_imbalance_diff_snps,
    }[mode]
    current = {
        "single": get_imbalance_sc,
        "shared": get_compared_imbalance,
        "different": get_compared_imbalance_diff_snps,
    }[mode]
    options = {
        "sample": "sample1",
        "groups": ["A", "B"],
        "phased": phased,
        "pseudocount": pc,
        "min_count": min_count,
    }
    if scenario == "overlap" and mode == "shared":
        # The archived join on index alone multiplies votes across overlapping
        # features. Keep every site for dispersion, run each feature through
        # the untouched archive separately, then correct the full family.
        from scipy.stats import false_discovery_control

        frames = {}
        for _, links in historical.uns["feature"].groupby("region", sort=False):
            one = historical.copy()
            one.uns["feature"] = links.copy()
            for key, frame in reference(one, **options).items():
                frames.setdefault(key, []).append(frame)
        expected = {}
        for key, parts in frames.items():
            joined = pd.concat(parts, ignore_index=True)
            joined["fdr_pval"] = false_discovery_control(joined["pval"], method="bh")
            expected[key] = joined
    else:
        expected = reference(historical.copy(), **options)
    actual = current(historical.T.copy(), **options)
    assert expected.keys() == actual.keys()
    for key in expected:
        comparison = compare_frames(expected[key], actual[key])
        assert comparison["status"] == "PASS", comparison


@pytest.mark.parametrize("phased", [False, True, None])
def test_automatic_sample_selection_filters_like_explicit_selection(phased):
    current = single_cell_counts().T.copy()
    current.var.loc[current.var.index[0], "sample1"] = "0/0"
    automatic = process_adata_inputs(current.copy(), phased=phased)
    explicit = process_adata_inputs(current.copy(), sample="sample1", phased=phased)
    assert automatic.sample == explicit.sample == "sample1"
    assert automatic.phased == explicit.phased
    assert automatic.adata.n_vars == explicit.adata.n_vars == 5
    pd.testing.assert_frame_equal(automatic.adata.var, explicit.adata.var)
    pd.testing.assert_frame_equal(automatic.adata.uns["feature"], explicit.adata.uns["feature"])
    np.testing.assert_array_equal(
        automatic.adata.layers["ref"].toarray(), explicit.adata.layers["ref"].toarray()
    )


@pytest.mark.parametrize("sample", [None, "sample1"])
@pytest.mark.parametrize("requested_phase", [None, True, False])
@pytest.mark.parametrize(
    "genotypes,expected_phase",
    [
        (["0|1", "1|0"] * 3, True),
        (["0|1", "1|0", "0/1", "1/0", "0|1", "1|0"], False),
        (["0|1"] * 6, True),
        (["1|0"] * 6, True),
        (["0/1", "1/0"] * 3, False),
    ],
)
def test_single_cell_phasing_uses_retained_heterozygotes(
    sample, requested_phase, genotypes, expected_phase
):
    current = single_cell_counts().T.copy()
    current.var["sample1"] = genotypes
    if requested_phase is True and not expected_phase:
        with pytest.raises(ValueError, match="--phased"):
            process_adata_inputs(current, sample=sample, phased=requested_phase)
        return
    if requested_phase is None and not expected_phase:
        with pytest.warns(UserWarning, match="Switching to unphased model"):
            prepared = process_adata_inputs(current, sample=sample, phased=requested_phase)
    else:
        prepared = process_adata_inputs(current, sample=sample, phased=requested_phase)
    assert prepared.phased is (expected_phase and requested_phase is not False)
    assert prepared.adata.n_vars == len(genotypes)


@pytest.mark.parametrize("sample", [None, "sample1"])
@pytest.mark.parametrize("mode", ["single", "shared", "different"])
@pytest.mark.historical_reference
def test_mixed_phasing_matches_unphased_archived_inference(sample, mode):
    historical = single_cell_counts()
    historical.obs["sample1"] = ["0|1", "1|0", "0/1", "1/0", "0|1", "1|0"]
    with pytest.warns(UserWarning, match="Switching to unphased model"):
        prepared = process_adata_inputs(historical.T.copy(), sample=sample, phased=None)
    archive = load_archive()
    reference = {
        "single": archive["as_analysis_sc"].get_imbalance_sc,
        "shared": archive["compare_ai"].get_compared_imbalance,
        "different": archive["compare_ai"].get_compared_imbalance_diff_snps,
    }[mode]
    function = {
        "single": get_imbalance_sc,
        "shared": get_compared_imbalance,
        "different": get_compared_imbalance_diff_snps,
    }[mode]
    options = {"sample": "sample1", "groups": prepared.groups, "min_count": 10}
    expected = reference(historical, phased=False, **options)
    actual = function(prepared.adata, phased=prepared.phased, **options)
    assert expected.keys() == actual.keys()
    for key in expected:
        comparison = compare_frames(expected[key], actual[key])
        assert comparison["status"] == "PASS", comparison


@pytest.mark.parametrize("sample", [None, "sample1"])
def test_sample_selection_rejects_no_heterozygotes(sample):
    current = single_cell_counts().T.copy()
    current.var["sample1"] = "0/0"
    with pytest.raises(ValueError, match="Heterozygous genotypes not found"):
        process_adata_inputs(current, sample=sample)


@pytest.mark.parametrize("cutoff", [0.5, 1, 3])
def test_outlier_filtering_matches_archived_feature_reindexing(cutoff):
    from analysis.as_analysis_sc import adata_count_qc

    historical = single_cell_counts()
    historical.obs.loc[historical.obs.index[0], "ref_count"] = 10000
    expected = load_archive()["as_analysis_sc"].adata_count_qc(historical.copy(), z_cutoff=cutoff)
    actual = adata_count_qc(historical.T.copy(), z_cutoff=cutoff)
    np.testing.assert_array_equal(
        actual.layers["ref"].toarray(), expected.layers["ref"].toarray().T
    )
    pd.testing.assert_frame_equal(actual.uns["feature"], expected.uns["feature"])


@pytest.mark.parametrize("phased", [False, True, None])
def test_missing_genotypes_force_unphased_and_missing_groups_fail(phased):
    current = single_cell_counts().T.copy()
    del current.uns["samples"]
    if phased is True:
        with pytest.raises(ValueError, match="--phased"):
            process_adata_inputs(current.copy(), phased=phased)
        return
    prepared = process_adata_inputs(current.copy(), phased=phased)
    assert prepared.phased is False
    assert prepared.sample is None
    with pytest.raises(KeyError, match="not found"):
        process_adata_inputs(current, groups=["missing"], phased=phased)


@pytest.mark.rust
@pytest.mark.parametrize("unit", ["snv", "atac", "rna"])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.historical_reference
def test_bulk_archive_parity(tmp_path, unit, phased, pc):
    region = {"snv": None, "atac": "region", "rna": "gene"}[unit]
    counts = bulk_counts().drop(
        columns=["region", "gene"] if unit == "snv" else ["gene"] if unit == "atac" else ["region"]
    )
    count_file, output = tmp_path / "counts.tsv", tmp_path / "results.tsv"
    counts.to_csv(count_file, sep="\t", index=False)
    run_ai_analysis(
        count_file,
        model="single",
        phased=phased,
        region_col=region,
        pseudocount=pc,
        out_file=str(output),
        numeric_policy="original-csv",
    )
    expected = (
        load_archive()["as_analysis"]
        .get_imbalance(
            str(count_file), method="single", phased=phased, region_col=region, pseudocount=pc
        )
        .rename(columns={"variant": "region", "gene": "region"})
    )
    actual = pd.read_csv(output, sep="\t")
    comparison = compare_frames(expected, actual)
    assert comparison["status"] == "PASS", comparison


@pytest.mark.rust
@pytest.mark.parametrize(
    "unit,phased", [("snv", False), ("snv", True), ("atac", False), ("rna", False)]
)
@pytest.mark.parametrize("pc", [0, 1])
@pytest.mark.historical_reference
def test_linear_shape_adapted_reference(tmp_path, unit, phased, pc):
    # The fixture records the reference-only adaptations. Phased multi-SNP
    # linear results are excluded because the archive silently ignored phasing.
    region = {"snv": None, "atac": "region", "rna": "gene"}[unit]
    counts = bulk_counts().drop(
        columns=["region", "gene"] if unit == "snv" else ["gene"] if unit == "atac" else ["region"]
    )
    count_file, output = tmp_path / "counts.tsv", tmp_path / "results.tsv"
    counts.to_csv(count_file, sep="\t", index=False)
    run_ai_analysis(
        count_file,
        model="linear",
        phased=phased,
        region_col=region,
        pseudocount=pc,
        out_file=str(output),
        numeric_policy="original-csv",
    )
    modules = load_archive()
    adapt_linear_reference(modules)
    select_linear_fit(modules)
    expected = (
        modules["as_analysis"]
        .get_imbalance(
            str(count_file), method="linear", phased=phased, region_col=region, pseudocount=pc
        )
        .rename(columns={"variant": "region", "gene": "region"})
    )
    comparison = compare_frames(expected, pd.read_csv(output, sep="\t"))
    assert comparison["status"] == "PASS", comparison


@pytest.mark.parametrize("mode", ["single", "shared", "different"])
@pytest.mark.parametrize("phased", [False, True])
@pytest.mark.parametrize("pc", [0, 1])
def test_single_cell_archive_parity(mode, phased, pc):
    current = single_cell_counts().T.copy()
    prepared = process_adata_inputs(current, sample="sample1", phased=phased)
    function = {
        "single": get_imbalance_sc,
        "shared": get_compared_imbalance,
        "different": get_compared_imbalance_diff_snps,
    }[mode]
    actual = function(
        prepared.adata,
        sample=prepared.sample,
        phased=prepared.phased,
        groups=prepared.groups,
        pseudocount=pc,
        min_count=10,
    )
    expected = REFERENCE["single_cell"][f"{mode}/{phased}/{pc}"]
    assert set(expected) == {str(k) for k in actual}
    for key, frame in actual.items():
        comparison = compare_frames(pd.DataFrame(expected[str(key)]), frame)
        assert comparison["status"] == "PASS", comparison


def test_barcode_mapping_and_genotype_filter_preserve_feature_indices(tmp_path):
    current = single_cell_counts().T.copy()
    current.var.loc[current.var.index[1], "sample1"] = "0/0"
    mapping = tmp_path / "groups.tsv"
    mapping.write_text("cell0\tnewA\ncell1\tnewA\ncell2\tnewB\ncell3\tnewB\n")
    prepared = process_adata_inputs(current, bc_map=mapping, sample="sample1", phased=False)
    assert prepared.adata.shape == (4, 5)
    assert prepared.adata.obs["group"].tolist() == ["newA", "newA", "newB", "newB"]
    assert prepared.adata.var["index"].tolist() == list(range(5))
    assert prepared.adata.uns["feature"]["index"].tolist() == list(range(5))
    assert prepared.adata.uns["feature"]["region"].tolist() == ["p0", "p1", "p2", "p2", "p2"]


def test_unphased_counts_without_genotype_metadata():
    current = single_cell_counts().T.copy()
    del current.uns["samples"]
    current.var = current.var.drop(columns="sample1")
    prepared = process_adata_inputs(current)
    assert prepared.sample is None
    assert prepared.phased is False
    assert set(get_imbalance_sc(prepared.adata, groups=prepared.groups)) == {"A", "B"}


@pytest.mark.parametrize("mode", ["shared", "different"])
def test_differential_sums_do_not_wrap_at_uint16(monkeypatch, mode):
    import analysis.compare_ai as comparison

    current = single_cell_counts().T.copy()
    current.layers["ref"] = current.layers["ref"].astype(np.uint32) * 10000
    current.layers["alt"] = current.layers["alt"].astype(np.uint32) * 10000
    captured = []
    if mode == "shared":

        def capture(disp, ref1, n1, ref2, n2, regions, gt):
            captured.append((ref1.copy(), n1.copy(), ref2.copy(), n2.copy()))
            return pd.DataFrame({"region": ["p0"]})

        monkeypatch.setattr(comparison, "compare_imbalance_between_groups", capture)
        function = comparison.get_compared_imbalance
    else:

        def capture(disp, ref1, n1, gt1, regions1, ref2, n2, gt2, regions2):
            captured.append((ref1.copy(), n1.copy(), ref2.copy(), n2.copy()))
            return pd.DataFrame({"region": ["p0"]})

        monkeypatch.setattr(comparison, "compare_imbalance_between_groups_diff_snps", capture)
        function = comparison.get_compared_imbalance_diff_snps
    function(current, sample="sample1", phased=False, pseudocount=0)
    assert len(captured) == 1
    ref1, n1, ref2, n2 = captured[0]
    np.testing.assert_array_equal(ref1, np.asarray(current.layers["ref"][:2].sum(axis=0)).ravel())
    np.testing.assert_array_equal(ref2, np.asarray(current.layers["ref"][2:].sum(axis=0)).ravel())
    np.testing.assert_array_equal(n1, np.full(6, 200000))
    np.testing.assert_array_equal(n2, np.full(6, 200000))


@pytest.mark.parametrize("command", ["find-imbalance-sc", "compare-imbalance"])
def test_single_cell_cli_reads_current_count_layout(tmp_path, command):
    from analysis.__main__ import app

    counts, groups, output = tmp_path / "counts.h5ad", tmp_path / "groups.tsv", tmp_path / "ai.tsv"
    single_cell_counts().T.copy().write_h5ad(counts)
    groups.write_text("cell0\tA\ncell1\tA\ncell2\tB\ncell3\tB\n")
    result = CliRunner().invoke(
        app, [command, str(counts), str(groups), "--sample", "sample1", "--out_file", str(output)]
    )
    assert result.exit_code == 0, result.output + repr(result.exception)
    files = sorted(tmp_path.glob("ai_*.tsv"))
    assert len(files) == (2 if command == "find-imbalance-sc" else 1)
    assert all(not pd.read_csv(file, sep="\t").empty for file in files)


@pytest.mark.parametrize("command", ["find-imbalance-sc", "compare-imbalance"])
@pytest.mark.parametrize("explicit_sample", [False, True])
def test_single_cell_cli_mixed_phasing_requires_auto_or_unphased(
    tmp_path, command, explicit_sample
):
    from analysis.__main__ import app

    current = single_cell_counts().T.copy()
    current.var["sample1"] = ["0|1", "1|0", "0/1", "1/0", "0|1", "1|0"]
    counts, groups = tmp_path / "counts.h5ad", tmp_path / "groups.tsv"
    current.write_h5ad(counts)
    groups.write_text("cell0\tA\ncell1\tA\ncell2\tB\ncell3\tB\n")
    arguments = [command, str(counts), str(groups), "-o", str(tmp_path / "ai.tsv")]
    if explicit_sample:
        arguments.extend(["--sample", "sample1"])
    runner = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})
    rejected = runner.invoke(app, [*arguments, "--phased"])
    assert rejected.exit_code == 2
    assert "--phased" in re.sub(r"\x1b\[[0-9;]*m", "", rejected.output)
    assert not list(tmp_path.glob("ai_*.tsv"))
    with pytest.warns(UserWarning, match="Switching to unphased model"):
        result = CliRunner().invoke(app, arguments)
    assert result.exit_code == 0, result.output + repr(result.exception)
    files = sorted(tmp_path.glob("ai_*.tsv"))
    assert len(files) == (2 if command == "find-imbalance-sc" else 1)
    assert all(not pd.read_csv(file, sep="\t").empty for file in files)


@pytest.mark.parametrize("command", ["find-imbalance-sc", "compare-imbalance"])
@pytest.mark.parametrize("orientation", ["0|1", "1|0"])
def test_single_cell_cli_one_orientation_uses_phased_inference(tmp_path, command, orientation):
    from analysis.__main__ import app

    current = single_cell_counts().T.copy()
    current.var["sample1"] = orientation
    counts, groups = tmp_path / "counts.h5ad", tmp_path / "groups.tsv"
    current.write_h5ad(counts)
    groups.write_text("cell0\tA\ncell1\tA\ncell2\tB\ncell3\tB\n")
    outputs = {}
    for mode, flags in (("auto", []), ("phased", ["--phased"]), ("unphased", ["--unphased"])):
        args = [command, str(counts), str(groups), *flags, "-o", str(tmp_path / f"{mode}.tsv")]
        result = CliRunner().invoke(app, args)
        assert result.exit_code == 0, result.output + repr(result.exception)
        outputs[mode] = [p.read_bytes() for p in sorted(tmp_path.glob(f"{mode}_*.tsv"))]
        assert len(outputs[mode]) == (2 if command == "find-imbalance-sc" else 1)
    assert outputs["auto"] == outputs["phased"]
    assert outputs["phased"] != outputs["unphased"]


@pytest.mark.parametrize("total,narrow", [(65534, True), (65535, False), (65536, False)])
@pytest.mark.parametrize("pc", [0, 1])
def test_single_cell_inference_precision_boundary(total, narrow, pc):
    from analysis.as_analysis import prepare_inference_counts

    ref, n = prepare_inference_counts(
        np.array([10, total - 100 - 2 * pc], dtype=np.uint64),
        np.array([20, 100], dtype=np.uint64),
        pc,
    )
    expected_dtype = np.uint16 if narrow else np.uint64
    assert ref.dtype == n.dtype == expected_dtype
    np.testing.assert_array_equal(ref, [10 + pc, total - 100 - pc])
    np.testing.assert_array_equal(n, [30 + 2 * pc, total])


@pytest.mark.parametrize("mode", ["single", "shared", "different"])
def test_large_single_cell_inference_remains_finite(mode):
    current = single_cell_counts().T.copy()
    current.layers["ref"] = current.layers["ref"].astype(np.uint64) * 10000
    current.layers["alt"] = current.layers["alt"].astype(np.uint64) * 10000
    function = {
        "single": get_imbalance_sc,
        "shared": get_compared_imbalance,
        "different": get_compared_imbalance_diff_snps,
    }[mode]
    results = function(current, sample="sample1", phased=False, pseudocount=0)
    assert results
    for frame in results.values():
        assert not frame.empty
        assert np.isfinite(frame.select_dtypes(include=np.number).to_numpy()).all()


@pytest.mark.parametrize("overflow", ["pseudocount", "total", "n_plus_one"])
def test_single_cell_precision_never_wraps_uint64(overflow):
    from analysis.as_analysis import prepare_inference_counts

    maximum = np.iinfo(np.uint64).max
    ref, alt, pc = {
        "pseudocount": (maximum, 0, 1),
        "total": (maximum - 1, 2, 0),
        "n_plus_one": (maximum - 1, 1, 0),
    }[overflow]
    with pytest.raises(OverflowError):
        prepare_inference_counts(
            np.array([ref], dtype=np.uint64), np.array([alt], dtype=np.uint64), pc
        )


@pytest.mark.rust
@pytest.mark.parametrize(
    "section,key", [(section, key) for section in ["bulk", "linear"] for key in REFERENCE[section]]
)
def test_bulk_frozen_wide_reference_all_supported_runtimes(tmp_path, section, key):
    """Frozen archived DataFrame outputs remain independent of the active SciPy."""
    import wasp2_rust

    unit, phase, pc = key.split("/")
    region = {"snv": None, "atac": "region", "rna": "gene"}[unit]
    counts = bulk_counts().drop(
        columns=["region", "gene"] if unit == "snv" else ["gene"] if unit == "atac" else ["region"]
    )
    path = tmp_path / "counts.tsv"
    counts.to_csv(path, sep="\t", index=False)
    actual = wasp2_rust.analyze_imbalance_run(
        str(path),
        method="single" if section == "bulk" else "linear",
        phased=phase == "True",
        region_col=region,
        pseudocount=int(pc),
        numeric_policy="wide",
    )
    comparison = compare_frames(
        pd.DataFrame(REFERENCE[section][key]), pd.DataFrame(actual["results"])
    )
    assert comparison["status"] == "PASS", comparison
