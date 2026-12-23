"""Allelic imbalance analysis pipeline.

Main entry point for running the beta-binomial allelic imbalance analysis
using the Rust-accelerated backend.
"""

from __future__ import annotations

import logging
from csv import reader
from pathlib import Path
from typing import Any, Literal

import pandas as pd

from .run_analysis_per_donor import run_per_donor_analysis

# Rust analysis (required; no Python fallback)
try:
    from wasp2_rust import analyze_imbalance as rust_analyze_imbalance
    from wasp2_rust import analyze_imbalance_with_offset_py as rust_analyze_imbalance_with_offset
except ImportError:
    rust_analyze_imbalance = None
    rust_analyze_imbalance_with_offset = None

logger = logging.getLogger(__name__)

_COUNT_METADATA_COLUMNS = {
    "chrom",
    "pos0",
    "start",
    "pos",
    "end",
    "stop",
    "ref",
    "alt",
    "GT",
    "genotype",
    "ref_count",
    "alt_count",
    "other_count",
    "total_count",
    "N",
    "sample",
    "donor_id",
    "vcf_sample",
    "variant_type",
    "direction",
    "subcontext",
    "indel_len",
    "ref_count_1b",
    "alt_count_1b",
    "ref_count_1a",
    "alt_count_1a",
    "nested_1a_subset_1b",
    "eta_capture_offset",
    "se_log_eta",
    "theta_adjusted_1b",
    "theta_sens_10pct_lo",
    "theta_sens_10pct_hi",
    "haplotype_inferred_ref_count",
    "haplotype_inferred_alt_count",
    "haplotype_inferred_only_ref_count",
    "haplotype_inferred_only_alt_count",
    "combined_direct_plus_inferred_ref_count",
    "combined_direct_plus_inferred_alt_count",
}


class WaspAnalysisData:
    """Container for allelic imbalance analysis configuration.

    Attributes
    ----------
    count_file : str | Path
        Path to the count TSV file.
    region_col : str | None
        Column name for grouping variants by region.
    groupby : str | None
        Column name for additional grouping (e.g., parent gene).
    out_file : str
        Output file path for results.
    phased : bool
        Whether to use phased genotype information.
    model : Literal["single", "linear"]
        Dispersion model type.
    min_count : int
        Minimum total allele count threshold.
    pseudocount : int
        Pseudocount to add to allele counts.
    """

    def __init__(
        self,
        count_file: str | Path,
        min_count: int | None = None,
        pseudocount: int | None = None,
        phased: bool | None = None,
        model: str | None = None,
        out_file: str | None = None,
        region_col: str | None = None,
        groupby: str | None = None,
        per_variant: bool = False,
    ) -> None:
        # Per-variant (SNV-solo) mode cannot also name a region column: per-variant tests each
        # SNV independently, whereas region_col groups variants by that column.
        if per_variant and (region_col is not None or groupby is not None):
            raise ValueError(
                "per_variant cannot be combined with region_col or groupby: per-variant tests each SNV "
                "independently, while region_col groups by that column. Choose one."
            )
        self.per_variant: bool = per_variant

        # User input data
        self.count_file = count_file
        self.region_col = region_col
        self.groupby = groupby
        self.out_file = out_file

        self.phased: bool = bool(phased)

        # Default to single dispersion model
        if model == "linear":
            self.model: Literal["single", "linear"] = "linear"
        else:
            self.model = "single"

        # Default min count of 10, pseudocount of 1
        self.min_count: int = 10 if min_count is None else min_count
        self.pseudocount: int = 1 if pseudocount is None else pseudocount

        # Read header only for validation (supporting both plain `.tsv` and `.tsv.gz`):
        import gzip as _gzip

        _open_hdr = (
            _gzip.open(self.count_file, "rt", encoding="utf-8")
            if str(self.count_file).endswith(".gz")
            else open(self.count_file, encoding="utf-8")
        )
        with _open_hdr as f:
            count_cols = next(reader(f, delimiter="\t"), None)
        if not count_cols:
            raise ValueError(f"Count table is empty or has no header: {self.count_file}")

        # Feature columns are the fields not owned by the variant/count schema. Identifying
        # them by name keeps pos0, sample, and donor metadata from becoming grouping keys.
        feature_cols = [col for col in count_cols if col not in _COUNT_METADATA_COLUMNS]

        # Skip auto-detection in per-variant mode so the Rust backend groups by chrom/pos.
        if self.region_col is None and not self.per_variant:
            if feature_cols:
                self.region_col = feature_cols[0]

        # By default group by feature rather than parent?
        if self.groupby is not None:
            # If denoting to group by feature
            if (self.region_col is None) or (self.groupby == self.region_col):
                self.groupby = None

            elif self.groupby not in feature_cols:
                logger.warning("%s not found in columns %s", self.groupby, count_cols)
                self.groupby = None

        # Create default outfile
        if self.out_file is None:
            self.out_file = str(Path.cwd() / "ai_results.tsv")


def _load_capture_offset_rows(
    count_path: Path,
    mode: str,
    offset_file: str | None,
    offset_value: float | None,
) -> list[tuple[str, int, str, str, float, float]]:
    import csv
    import math

    if mode == "sidecar":
        cstem = count_path.stem if count_path.suffix else count_path.name
        sidecar_p = (
            Path(offset_file).resolve()
            if offset_file is not None
            else (count_path.parent / f"{cstem}.indel_combinatorics_counts.tsv")
        )
        if not sidecar_p.is_file():
            raise FileNotFoundError(
                f"--capture-offset-mode sidecar requires sidecar file (not found: {sidecar_p})"
            )
        rows_out: list[tuple[str, int, str, str, float, float]] = []
        with sidecar_p.open("r", encoding="utf-8") as sf:
            rdr = csv.DictReader(sf, delimiter="\t")
            fieldnames = rdr.fieldnames or []
            missing_cols = [
                col
                for col in ("chrom", "pos", "ref", "alt", "eta_capture_offset")
                if col not in fieldnames
            ]
            if missing_cols:
                raise ValueError(
                    f"Sidecar {sidecar_p} lacks required column(s): {', '.join(missing_cols)}"
                )
            for row in rdr:
                eta_raw = (row.get("eta_capture_offset") or "").strip()
                if not eta_raw or eta_raw.lower() in ("na", "none", "null"):
                    continue
                eta_f = float(eta_raw)
                if not math.isfinite(eta_f) or eta_f <= 0.0:
                    raise ValueError(f"Invalid eta_capture_offset {eta_raw!r} in {sidecar_p}")
                se_raw = (row.get("se_log_eta") or "").strip()
                se_f = (
                    float(se_raw)
                    if se_raw and se_raw.lower() not in ("na", "none", "null")
                    else 0.0
                )
                rows_out.append(
                    (
                        str(row["chrom"]),
                        int(row["pos"]),
                        str(row["ref"]),
                        str(row["alt"]),
                        eta_f,
                        max(0.0, se_f),
                    )
                )
        return rows_out

    if offset_value is None or not math.isfinite(float(offset_value)):
        raise ValueError(f"--capture-offset-mode {mode!r} requires finite --capture-offset-value")
    eta_fixed = float(offset_value) if mode == "fixed-eta" else math.exp(float(offset_value))
    if eta_fixed <= 0.0 or not math.isfinite(eta_fixed):
        raise ValueError("--capture-offset-value produced non-positive eta")
    rows_fixed: list[tuple[str, int, str, str, float, float]] = []
    import gzip as _gzip

    _open_cnt = (
        _gzip.open(count_path, "rt", encoding="utf-8")
        if str(count_path).endswith(".gz")
        else count_path.open("r", encoding="utf-8")
    )
    with _open_cnt as cf:
        rdr_c = csv.DictReader(cf, delimiter="\t")
        for row in rdr_c:
            r_s = str(row["ref"])
            a_s = str(row["alt"])
            if len(r_s) != len(a_s):
                # `[MEDIUM-5]` Fix: Orient longer-over-shorter physical `eta` by `sign(|alt| - |ref|)`:
                eta_oriented = eta_fixed if len(a_s) > len(r_s) else (1.0 / eta_fixed)
                rows_fixed.append((str(row["chrom"]), int(row["pos"]), r_s, a_s, eta_oriented, 0.0))
    return rows_fixed


def run_ai_analysis(
    count_file: str | Path,
    min_count: int | None = None,
    pseudocount: int | None = None,
    phased: bool | None = None,
    model: str | None = None,
    out_file: str | None = None,
    region_col: str | None = None,
    groupby: str | None = None,
    per_variant: bool = False,
    scope: str | None = None,
    unit: str | None = None,
    dispersion_scope: str = "per-donor",
    min_donor_observations: int = 50,
    expected_manifest_sha256: str | None = None,
    capture_offset_mode: str = "none",
    capture_offset_file: str | None = None,
    capture_offset_value: float | None = None,
    experimental_context_calibration: bool = False,
    reference: str | Path | None = None,
    calibration_mode: str | None = None,
    matched_control_counts: str | Path | None = None,
    anchor_dispersion_counts: str | Path | None = None,
    fixed_family_fdr: bool = False,
    numeric_policy: str | None = None,
) -> dict[str, Any] | None:
    """Run allelic imbalance analysis pipeline.

    Parameters
    ----------
    count_file : str | Path
        Path to TSV file with allele counts.
    min_count : int | None, optional
        Minimum total count threshold, by default 10.
    pseudocount : int | None, optional
        Pseudocount to add. Defaults to 1 for donor-local analysis and for
        the legacy route.
    phased : bool | None, optional
        Use phased genotype information, by default False.
    model : str | None, optional
        Dispersion model ('single' or 'linear'), by default 'single'.
    out_file : str | None, optional
        Output file path, by default 'ai_results.tsv'.
    region_col : str | None, optional
        Column name for grouping variants.
    groupby : str | None, optional
        Parent column to use instead of the feature column for grouping in Rust.
    per_variant : bool, optional
        Test each SNV independently (per-variant) instead of grouping by a region column.
        Forces per-variant even when a region column is present. Default False.
    scope : str | None, optional
        Set to ``"per-donor"`` to use donor-local orchestration.
    unit : str | None, optional
        Donor-local analysis unit: ``"snv"`` or ``"feature"``; ``"peak"`` is an alias.
    dispersion_scope : str, optional
        Fit dispersion globally or independently per donor, by default ``"per-donor"``.
    min_donor_observations : int, optional
        Minimum eligible unique donor-SNV rows required for inference, by default 50.
    expected_manifest_sha256 : str | None, optional
        External trust anchor for a locked count bundle manifest.

    Raises
    ------
    RuntimeError
        If Rust analysis extension is not available.
    """
    if model not in {None, "single", "linear"}:
        raise ValueError("model must be 'single' or 'linear'")
    norm_offset_mode = (capture_offset_mode or "none").strip().lower().replace("_", "-")
    if norm_offset_mode not in {"none", "sidecar", "fixed-eta", "fixed-log-eta"}:
        raise ValueError(
            "capture_offset_mode must be 'none', 'sidecar', 'fixed-eta', or 'fixed-log-eta'"
        )
    if norm_offset_mode != "none" and scope is not None:
        raise ValueError(
            "Experimental --capture-offset-mode is currently supported in bulk analysis mode (omit --scope)"
        )

    has_exp_cal_opts = any(
        opt is not None
        for opt in (reference, calibration_mode, matched_control_counts, anchor_dispersion_counts)
    ) or bool(fixed_family_fdr)

    if numeric_policy is not None and numeric_policy not in {"original-csv", "centered"}:
        raise ValueError("numeric_policy must be 'original-csv' or 'centered'")
    if numeric_policy == "centered" and (
        model not in (None, "single")
        or norm_offset_mode != "none"
        or experimental_context_calibration
    ):
        raise ValueError(
            "Centered arithmetic requires single dispersion without offsets or context calibration."
        )
    policy_args = {"numeric_policy": numeric_policy} if numeric_policy is not None else {}

    if not experimental_context_calibration and has_exp_cal_opts:
        raise ValueError(
            "--reference, --calibration-mode, --matched-control-counts, "
            "--anchor-dispersion-counts, and --fixed-family-fdr require "
            "--experimental-context-calibration"
        )

    if experimental_context_calibration:
        if (
            norm_offset_mode != "none"
            or capture_offset_file is not None
            or capture_offset_value is not None
        ):
            raise ValueError(
                "mutually_exclusive_bias_correction: "
                "--experimental-context-calibration cannot be combined with "
                "--capture-offset-mode, --capture-offset-file, or --capture-offset-value "
                "(combining both would double-correct length-asymmetric indel capture bias)."
            )
        if scope is not None:
            raise ValueError(
                "outside_experimental_scope:per_donor_not_supported_with_context_calibration "
                "(--experimental-context-calibration cannot be combined with --scope per-donor)"
            )
        if unit is not None:
            raise ValueError(
                "outside_experimental_scope:unit_not_supported_with_context_calibration"
            )
        if dispersion_scope != "per-donor":
            raise ValueError(
                "outside_experimental_scope:dispersion_scope_not_supported_with_context_calibration"
            )
        if expected_manifest_sha256 is not None:
            raise ValueError(
                "outside_experimental_scope:manifest_bundle_not_supported_with_context_calibration"
            )
        if reference is None:
            raise ValueError(
                "outside_experimental_scope:reference_fasta_required "
                "(--experimental-context-calibration requires --reference <ref.fa>)"
            )
        if calibration_mode is None:
            raise ValueError(
                "outside_experimental_scope:calibration_mode_required "
                "(--experimental-context-calibration requires --calibration-mode "
                "matched-control or loco-in-assay)"
            )
        from .experimental_context_bb import run_experimental_context_calibrated_analysis

        cal_res = run_experimental_context_calibrated_analysis(
            count_file=count_file,
            reference=reference,
            calibration_mode=calibration_mode,
            matched_control_counts=matched_control_counts,
            anchor_dispersion_counts=anchor_dispersion_counts,
            min_count=10 if min_count is None else min_count,
            pseudocount=1 if pseudocount is None else pseudocount,
            phased=bool(phased),
            model="single" if model is None else model,
            out_file=out_file,
            region_col=region_col,
            groupby=groupby,
            per_variant=per_variant,
            fixed_family_fdr=fixed_family_fdr,
        )
        return {"results": cal_res["results"], "audit_json": cal_res["audit_json"]}
    if scope is not None:
        if scope != "per-donor":
            raise ValueError("scope must be 'per-donor'")
        if unit not in {"snv", "feature", "peak"}:
            raise ValueError(
                "Per-donor analysis requires --unit snv or --unit feature (--unit peak is an alias)"
            )
        if groupby is not None or per_variant:
            raise ValueError("Per-donor analysis cannot use --groupby or --per-variant")
        if dispersion_scope not in {"global", "per-donor"}:
            raise ValueError("dispersion_scope must be 'global' or 'per-donor'")
        output = out_file if out_file is not None else str(Path.cwd() / "ai_results.tsv")
        return run_per_donor_analysis(
            count_file,
            output,
            unit=unit,
            **policy_args,
            model="single" if model is None else model,
            dispersion_scope=dispersion_scope,
            region_col=region_col,
            phased=bool(phased),
            min_count=10 if min_count is None else min_count,
            pseudocount=1 if pseudocount is None else pseudocount,
            min_donor_observations=min_donor_observations,
            expected_manifest_sha256=expected_manifest_sha256,
        )

    if unit is not None:
        raise ValueError("--unit requires --scope per-donor in the bulk analysis command")
    if dispersion_scope != "per-donor":
        raise ValueError("--dispersion-scope requires --scope per-donor")
    if expected_manifest_sha256 is not None:
        raise ValueError("--expected-manifest-sha256 requires --scope per-donor")

    # Store analysis data and params
    ai_files = WaspAnalysisData(
        count_file,
        min_count=min_count,
        pseudocount=pseudocount,
        phased=phased,
        model=model,
        out_file=out_file,
        region_col=region_col,
        groupby=groupby,
        per_variant=per_variant,
    )

    # Run analysis pipeline (Rust only)
    if rust_analyze_imbalance is None:
        raise RuntimeError(
            "Rust analysis extension not available. Build it with "
            "`maturin develop --release` in the WASP2 env."
        )

    if norm_offset_mode == "none":
        results = rust_analyze_imbalance(
            str(ai_files.count_file),
            min_count=ai_files.min_count,
            pseudocount=ai_files.pseudocount,
            method=ai_files.model,
            phased=ai_files.phased,
            region_col=ai_files.groupby or ai_files.region_col,
            **policy_args,
        )
    else:
        if rust_analyze_imbalance_with_offset is None:
            raise RuntimeError("Rust offset analysis extension not available.")
        offset_rows = _load_capture_offset_rows(
            Path(ai_files.count_file).resolve(),
            norm_offset_mode,
            capture_offset_file,
            capture_offset_value,
        )
        results = rust_analyze_imbalance_with_offset(
            str(ai_files.count_file),
            offset_rows,
            min_count=ai_files.min_count,
            pseudocount=ai_files.pseudocount,
            method=ai_files.model,
            phased=ai_files.phased,
            region_col=ai_files.groupby or ai_files.region_col,
        )
    if not results:
        cols = (
            [
                "region",
                "ref_count",
                "alt_count",
                "N",
                "snp_count",
                "null_ll",
                "alt_ll",
                "mu",
                "lrt",
                "pval",
                "fdr_pval",
            ]
            if norm_offset_mode == "none"
            else [
                "region",
                "ref_count",
                "alt_count",
                "N",
                "snp_count",
                "null_ll",
                "alt_ll",
                "mu",
                "lrt",
                "pval",
                "fdr_pval",
                "pval_marg",
                "fdr_pval_marg",
                "pval_sup",
                "fdr_pval_sup",
            ]
        )
        ai_df = pd.DataFrame(columns=cols)
    else:
        ai_df = pd.DataFrame(results)

    if "fdr_pval" in ai_df.columns:
        ai_df = ai_df.sort_values(by="fdr_pval", ascending=True)

    # Write results
    ai_df.to_csv(ai_files.out_file, sep="\t", header=True, index=False)

    # If the input count table has a companion combinatorics indel audit JSON, emit explicit
    # count-set and observation-model provenance alongside `ai_files.out_file` (never silently
    # conflating 1B expanded raw counts with an assumption-free 50:50 null):
    cpath = Path(ai_files.count_file).resolve()
    cstem = cpath.stem if cpath.suffix else cpath.name
    indel_audit_path = cpath.parent / f"{cstem}.indel_count_audit.json"
    if indel_audit_path.is_file():
        import json
        import sys

        audit_meta = json.loads(indel_audit_path.read_text(encoding="utf-8"))
        adm = str(audit_meta.get("admission_mode_primary_tsv", "unknown"))
        v_mode = str(audit_meta.get("variants_mode", "unknown"))
        notice = (
            "Testing raw 1B_expanded_admission integer counts under an unadjusted mu0=0.50 "
            "beta-binomial null; unequal REF/ALT horizon or aligner capture (eta != 1) is NOT "
            "absorbed automatically. Inspect companion .indel_combinatorics_counts.tsv and "
            "calibrated eta sensitivity intervals before attributing small shifts to biology."
            if adm == "expanded-1b"
            else (
                "Testing 1A_common_support integer counts under mu0=0.50 conditional on equal "
                "fragment-start density and equal post-selection survival across the shared "
                "enclosing domain."
            )
        )
        if adm == "expanded-1b":
            sys.stderr.write(f"NOTE [wasp2-analyze model provenance]: {notice}\n")
            sys.stderr.flush()
        out_p = Path(ai_files.out_file).resolve()
        ostem = out_p.stem if out_p.suffix else out_p.name
        prov_out = out_p.parent / f"{ostem}.ai_model_provenance.json"
        prov_out.write_text(
            json.dumps(
                {
                    "schema": "wasp2.analysis.model_provenance.v1",
                    "count_file": str(cpath),
                    "variants_mode": v_mode,
                    "count_set_admission_mode": adm,
                    "dedup_scope_effective": audit_meta.get("dedup_scope_effective"),
                    "indel_constructor": audit_meta.get("indel_constructor"),
                    "indel_background_policy": audit_meta.get("indel_background_policy"),
                    "emit_capture_offset_sidecar": audit_meta.get("emit_capture_offset"),
                    "capture_offset_mode": norm_offset_mode,
                    "statistical_null_tested": (
                        "beta_binomial_unadjusted_mu0_0.50"
                        if norm_offset_mode == "none"
                        else f"beta_binomial_experimental_capture_offset_{norm_offset_mode}"
                    ),
                    "dispersion_model": ai_files.model,
                    "phased": ai_files.phased,
                    "model_assumption_notice": notice,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )

    return None
