"""Single-cell allelic imbalance analysis functions.

Provides functions for analyzing allelic imbalance in single-cell data
stored in AnnData format with SNP counts in layers.

Orientation contract (scverse convention):

    obs = cells (barcodes); var = SNPs (variants).

SNP-level annotations (index, chrom, pos, ref, alt, genotype, ref_count,
alt_count) live on ``adata.var``; cell-level annotations (group) live on
``adata.obs``. The count layers (ref/alt/other) and X are ``(n_cells x n_SNP)``,
so pseudobulk per-SNP sums reduce over cells with ``axis=0``.
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np
import pandas as pd
from anndata import AnnData
from numpy.typing import NDArray
from scipy.optimize import OptimizeResult, minimize_scalar
from scipy.stats import chi2, false_discovery_control, zscore

# Local imports
from .as_analysis import (
    beta_binomial_logpmf,
    clamp_rho,
    opt_phased_new,
    opt_prob,
    opt_unphased_dp,
    prepare_inference_counts,
)

logger = logging.getLogger(__name__)


def _assert_obs_cells_var_snps(adata: AnnData) -> None:
    """Enforce the obs=cells / var=SNPs orientation contract.

    The flipped analyzer expects SNP-level annotations (``index`` plus the
    per-SNP ``ref_count``/``alt_count`` summaries) on ``adata.var`` and the
    per-SNP count layers oriented as ``(n_cells x n_SNP)``. This guards against
    silently mis-processing the legacy obs=SNPs orientation.
    """
    if "index" not in adata.var.columns:
        raise AssertionError(
            "Orientation contract violated: expected SNP-level 'index' column on "
            "adata.var (obs=cells/var=SNPs). Got var columns "
            f"{list(adata.var.columns)} / obs columns {list(adata.obs.columns)}."
        )
    if "ref" in adata.layers and adata.layers["ref"].shape != (adata.n_obs, adata.n_vars):
        raise AssertionError(
            "Orientation contract violated: layers must be (n_cells x n_SNP) = "
            f"({adata.n_obs} x {adata.n_vars}); got {adata.layers['ref'].shape}."
        )


def _feature_counts(adata: AnnData) -> AnnData:
    """Project regional fragment counts after fitting dispersion on unique sites."""
    links = adata.uns.get("feature")
    keys = ("feature_ref", "feature_alt")
    if links is None or "fragment_column" not in links:
        if any(key in adata.obsm for key in keys):
            raise ValueError("Missing feature links for fragment counts")
        return adata
    if not all(key in adata.obsm for key in keys):
        raise ValueError("Missing REF or ALT fragment counts for features")

    columns = links["fragment_column"].to_numpy()
    if (
        not links["fragment_column"].is_unique
        or (columns < 0).any()
        or any((columns >= adata.obsm[key].shape[1]).any() for key in keys)
    ):
        raise ValueError("Invalid feature fragment column")
    layers = {a: adata.obsm[f"feature_{a}"][:, columns] for a in ("ref", "alt")}
    var = adata.var.iloc[links["index"].to_numpy()].copy()
    var.index = pd.RangeIndex(len(var)).astype(str)
    var["index"] = range(len(var))
    feature = links[["region"]].reset_index(drop=True)
    feature["index"] = range(len(feature))
    return AnnData(obs=adata.obs.copy(), var=var, layers=layers, uns={"feature": feature})


def adata_count_qc(
    adata: AnnData, z_cutoff: float | None = None, gt_error: Any | None = None
) -> AnnData:
    # No need to prefilt
    if z_cutoff is None and gt_error is None:
        return adata

    # Filt outliers
    if z_cutoff is not None:
        _assert_obs_cells_var_snps(adata)

        snp_outliers = adata.var[["index", "ref_count", "alt_count"]].copy()
        snp_outliers["N"] = snp_outliers["ref_count"] + snp_outliers["alt_count"]
        snp_outliers = snp_outliers[np.abs(zscore(snp_outliers["N"])) > z_cutoff]  # At least 3

        # Todo: add option if there aren't any features
        # Get regions containing 1 or more outlier snps
        snp_outliers = snp_outliers.merge(adata.uns["feature"], on="index", how="left")

        outlier_regions = adata.uns["feature"].loc[
            adata.uns["feature"]["region"].isin(snp_outliers["region"].unique()), :
        ]

        # Remove outlier regions from adata (SNPs are columns now)
        adata = adata[:, ~adata.var["index"].isin(outlier_regions["index"])].copy()
        adata.var = adata.var.reset_index(drop=True)  # update index

        # Update valid regions and snps
        adata.uns["feature"] = (
            adata.uns["feature"]
            .merge(adata.var[["index"]].reset_index(names="filt_index"), on="index")
            .drop(columns="index")
            .rename(columns={"filt_index": "index"})
        )

        adata.var["index"] = adata.var.index  # Replace index column

    if gt_error is not None:
        pass

    return adata


def get_imbalance_sc(
    adata: AnnData,
    min_count: int = 10,
    pseudocount: int = 1,
    phased: bool = False,
    sample: str | None = None,
    groups: list[str] | None = None,
) -> dict[str, pd.DataFrame]:
    # Need to preparse input using process_adata_inputs()

    # Failsafe in case preparse somehow misses these
    if sample is None:
        phased = False

    # Orientation contract: obs=cells/var=SNPs (groups on cells = obs).
    _assert_obs_cells_var_snps(adata)

    if groups is None:
        groups = list(adata.obs["group"].dropna().unique())

    # Process initial minimums for whole data dispersion
    # region_cutoff = min_count + (2*pseudocount)
    snp_cutoff = 2 * pseudocount

    # Pseudobulk per-SNP sums reduce over cells (axis=0) now that cells are rows.
    ref_counts, n_counts = prepare_inference_counts(
        adata.layers["ref"].sum(axis=0, dtype=np.uint64).T.A1,
        adata.layers["alt"].sum(axis=0, dtype=np.uint64).T.A1,
        pseudocount,
    )

    # Calculate dispersion across dataset
    def opt_disp(rho: float, ref_data: NDArray[np.uint64], n_data: NDArray[np.uint64]) -> float:
        rho_safe = float(clamp_rho(rho))  # Prevent division by zero
        return float(
            -np.sum(
                beta_binomial_logpmf(
                    ref_data,
                    n_data,
                    (0.5 * (1 - rho_safe) / rho_safe),
                    (0.5 * (1 - rho_safe) / rho_safe),
                )
            )
        )

    disp_result: OptimizeResult = minimize_scalar(
        opt_disp, args=(ref_counts, n_counts), method="bounded", bounds=(0, 1)
    )
    disp: float = float(clamp_rho(disp_result["x"]))

    adata = _feature_counts(adata)
    df_dict: dict[str, pd.DataFrame] = {}

    # Loop through groups
    for group_name in groups:
        # Subset by group (cells are rows now)
        adata_sub = adata[adata.obs["group"] == group_name, :]

        # Create count data per group (per-SNP sums reduce over cells, axis=0)
        ref_counts_group, n_counts_group = prepare_inference_counts(
            adata_sub.layers["ref"].sum(axis=0, dtype=np.uint64).T.A1,
            adata_sub.layers["alt"].sum(axis=0, dtype=np.uint64).T.A1,
            pseudocount,
        )

        nonzero_idx = np.where(n_counts_group > snp_cutoff)  # Get indices where counts were found

        if nonzero_idx[0].size == 0:
            logger.warning("Skipping %s: no SNP counts found", group_name)
            continue

        # Remove snps with 0 counts from regions
        idx_df = pd.DataFrame({"index": nonzero_idx[0]}, dtype=np.uint32).reset_index(
            names="filt_index"
        )
        region_idx_df = adata.uns["feature"].merge(idx_df, on="index")

        # Check total allele counts/N per region
        region_n_df = region_idx_df.merge(
            pd.DataFrame(n_counts_group, columns=["N"]).reset_index(names="index"), on="index"
        )

        # region_n_df = adata.uns["feature"].merge(
        #     pd.DataFrame(n_counts_group, columns=["N"]).reset_index(names="index"),
        #     on="index")

        # Take into account pseudocounts added to total N
        region_agg_df = region_n_df.groupby("region", sort=False).agg(
            snp_idx=("index", tuple), num_snps=("index", "size"), N=("N", np.sum)
        )

        # Take into account pseudocounts added to total N
        region_agg_df["region_cutoff"] = (region_agg_df["num_snps"] * snp_cutoff) + min_count

        # Per group snp_dict
        region_snp_dict = region_agg_df.loc[
            region_agg_df["N"] >= region_agg_df["region_cutoff"], "snp_idx"
        ].to_dict()
        # region_snp_dict = region_agg_df.loc[region_agg_df["N"] >= region_cutoff, "snp_idx"].to_dict()

        if not region_snp_dict:
            logger.warning(
                "Skipping %s: no regions with total allele counts >= %d", group_name, min_count
            )
            continue

        gt_array_typed: NDArray[np.uint8] | None
        if phased:
            # Per-SNP genotype lives on var now (obs=cells/var=SNPs).
            gt_array_typed = adata.var[sample].str.split("|", n=1).str[0].to_numpy(dtype=np.uint8)
        else:
            gt_array_typed = None

        # CREATE sub function that processes subgroup
        df: pd.DataFrame = get_imbalance_per_group(
            ref_counts_group, n_counts_group, region_snp_dict, disp, gt_array=gt_array_typed
        )

        df_dict[group_name] = df

    return df_dict


def get_imbalance_per_group(
    ref_counts: NDArray[np.integer[Any]],
    n_counts: NDArray[np.integer[Any]],
    region_snp_dict: dict[int, tuple[int, ...]],
    disp: float,
    gt_array: NDArray[np.uint8] | None = None,
) -> pd.DataFrame:
    # Clamp dispersion parameter defensively at function entry
    disp = float(clamp_rho(disp))

    # Check if genotype phasing info available
    phased: bool
    if gt_array is None:
        phased = False
    else:
        phased = True

    n_regions = len(region_snp_dict)
    regions_out: list[int] = []
    num_snps_out = np.empty(n_regions, dtype=np.int64)
    mu_out = np.empty(n_regions, dtype=np.float64)
    null_ll_out = np.empty(n_regions, dtype=np.float64)
    alt_ll_out = np.empty(n_regions, dtype=np.float64)
    lrt_out = np.empty(n_regions, dtype=np.float64)

    # Precompute per-SNP null log-PMF once for all SNPs (elementwise identical to per-region calls).
    alpha_null = 0.5 * (1.0 - disp) / disp
    null_ll_all = np.asarray(
        beta_binomial_logpmf(ref_counts, n_counts, alpha_null, alpha_null),
        dtype=np.float64,
    )

    for reg_i, (region, snp_list) in enumerate(region_snp_dict.items()):
        snp_count = len(snp_list)
        if snp_count == 1:
            idx0 = snp_list[0]
            r0 = ref_counts[idx0]
            n0 = n_counts[idx0]
            null_ll = float(null_ll_all[idx0])
            if 0 < r0 < n0:
                mu = float(r0) / float(n0)
                opt_ll = float(opt_prob(mu, disp, r0, n0))
            else:
                res: OptimizeResult = minimize_scalar(
                    opt_prob,
                    args=(disp, r0, n0),
                    method="bounded",
                    bounds=(0, 1),
                )
                mu = float(res["x"])
                opt_ll = float(res["fun"])
        else:
            region_ref: NDArray[np.integer[Any]] = ref_counts[snp_list,]
            region_n: NDArray[np.integer[Any]] = n_counts[snp_list,]
            null_ll = float(np.sum(null_ll_all[snp_list,]))

            if phased:
                assert gt_array is not None  # Type guard for mypy
                region_gt: NDArray[np.uint8] = gt_array[snp_list,]

                # Make sure phase with respect to first snp ref
                if region_gt[0] > 0:
                    region_gt = 1 - region_gt

                res = minimize_scalar(
                    opt_phased_new,
                    args=(disp, region_ref, region_n, region_gt),
                    method="bounded",
                    bounds=(0, 1),
                )
                mu = float(res["x"])
                opt_ll = float(res["fun"])
            else:
                res = minimize_scalar(
                    opt_unphased_dp,
                    args=(disp, region_ref[:1], region_n[:1], region_ref[1:], region_n[1:]),
                    method="bounded",
                    bounds=(0, 1),
                )
                mu = float(res["x"])
                opt_ll = float(res["fun"])

        alt_ll: float = -1.0 * opt_ll
        regions_out.append(region)
        num_snps_out[reg_i] = snp_count
        mu_out[reg_i] = mu
        null_ll_out[reg_i] = null_ll
        alt_ll_out[reg_i] = alt_ll
        lrt_out[reg_i] = -2.0 * (null_ll - alt_ll)

    pval_out = chi2.sf(lrt_out, 1) if n_regions > 0 else np.empty(0, dtype=np.float64)

    # Create allelic imbalance df
    df: pd.DataFrame = pd.DataFrame(
        {
            "region": regions_out,
            "num_snps": num_snps_out,
            "mu": mu_out,
            "null_ll": null_ll_out,
            "alt_ll": alt_ll_out,
            "pval": pval_out,
        }
    )

    # fdr correction
    df["fdr_pval"] = false_discovery_control(df["pval"], method="bh")

    return df
