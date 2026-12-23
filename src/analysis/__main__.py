from enum import Enum
from typing import Annotated

import typer

from wasp2.cli import GroupedHelpCommand, create_version_callback, verbosity_callback

from .experimental_context_bb import EXPERIMENTAL_BANNER
from .run_analysis import run_ai_analysis


class AnalysisScopeChoice(str, Enum):
    per_donor = "per-donor"


class AnalysisUnitChoice(str, Enum):
    snv = "snv"
    feature = "feature"
    peak = "peak"


class NumericPolicyChoice(str, Enum):
    centered = "centered"
    original_csv = "original-csv"


class AnalysisModelChoice(str, Enum):
    single = "single"
    linear = "linear"


class DispersionScopeChoice(str, Enum):
    per_donor = "per-donor"
    global_ = "global"


class ContextCalibrationModeChoice(str, Enum):
    matched_control = "matched-control"
    loco_in_assay = "loco-in-assay"


_ANALYSIS_USER_RUNTIME_MARKERS = (
    "Count TSV ",
    "Required column ",
    "region_col ",
    "Failed to open TSV",
    "Failed to read TSV header",
    "Failed to read line ",
    "Blank row at line ",
    "fields; expected ",
    "Empty chromosome, REF, or ALT value",
    "not a biallelic REF/ALT observation",
    "Invalid pos at line ",
    "Position must be one-based",
    "Invalid ref_count at line ",
    "Invalid alt_count at line ",
    "Empty region at line ",
    "--phased requires",
    "raw read depth exceeds the supported range",
)


class CaptureOffsetModeChoice(str, Enum):
    none = "none"
    sidecar = "sidecar"
    fixed_eta = "fixed-eta"
    fixed_log_eta = "fixed-log-eta"


def _get_analysis_deps() -> dict[str, str]:
    """Get analysis-specific dependency versions."""
    import polars
    import scipy

    return {"polars": polars.__version__, "scipy": scipy.__version__}


_version_callback = create_version_callback(_get_analysis_deps)

app = typer.Typer(
    pretty_exceptions_short=False,
    rich_markup_mode="rich",
    help="[bold]WASP2 Analysis[/bold] - Detect and compare allelic imbalance.",
    epilog="[dim]Example: wasp2-analyze find-imbalance counts.tsv -o results.tsv[/dim]",
)


@app.callback(invoke_without_command=True)
def main(
    ctx: typer.Context,
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            "-V",
            callback=_version_callback,
            is_eager=True,
            help="Show version and dependency information.",
        ),
    ] = False,
    verbose: Annotated[
        bool,
        typer.Option("--verbose", "-v", help="Enable verbose output with detailed progress."),
    ] = False,
    quiet: Annotated[
        bool,
        typer.Option("--quiet", "-q", help="Suppress all output except errors."),
    ] = False,
) -> None:
    """WASP2 allelic imbalance analysis commands."""
    verbosity_callback(verbose, quiet)


@app.command(cls=GroupedHelpCommand)
def find_imbalance(
    ctx: typer.Context,
    counts: Annotated[
        str,
        typer.Argument(help="Count table, locked count bundle, or count_manifest.json."),
    ],
    min: Annotated[
        int | None,
        typer.Option(
            "--min",
            "--min_count",
            help="Minimum allele count for measuring imbalance. (Default: 10)",
        ),
    ] = None,
    pseudocount: Annotated[
        int | None,
        typer.Option(
            "-p",
            "--ps",
            "--pseudo",
            "--pseudocount",
            help=("Count added to each allele before testing (default 1)."),
        ),
    ] = None,
    out_file: Annotated[
        str | None,
        typer.Option(
            "--out_file",
            "--outfile",
            "--output",
            "--out",
            "-o",
            help="Output file for analysis. Defaults to ai_results.tsv",
        ),
    ] = None,
    phased: Annotated[
        bool | None,
        typer.Option(
            "--phased",
            help=(
                "Use phased heterozygous genotypes for haplotype inference. The default ignores phase."
            ),
        ),
    ] = False,
    model: Annotated[
        AnalysisModelChoice | None,
        typer.Option(
            "-m",
            "--model",
            help=("Dispersion model used for imbalance inference. Defaults to 'single'."),
        ),
    ] = None,
    region_col: Annotated[
        str | None,
        typer.Option(
            "--region-col",
            "--region_col",
            help=(
                "Feature identifier column. Locked feature bundles use 'region'; standalone "
                "feature tables require this option."
            ),
        ),
    ] = None,
    groupby: Annotated[
        str | None,
        typer.Option(
            "--groupby",
            "--group",
            "--parent_col",
            "--parent",
            help=("Group RNA features by the specified parent column before testing."),
        ),
    ] = None,
    per_variant: Annotated[
        bool,
        typer.Option(
            "--per-variant",
            "--snv-solo",
            "--per_variant",
            help=(
                "Test each SNV independently (per-variant) instead of grouping by region/peak. "
                "Forces per-variant even when a region column is present. "
                "Cannot be combined with --region_col."
            ),
        ),
    ] = False,
    scope: Annotated[
        AnalysisScopeChoice | None,
        typer.Option(
            "--scope",
            rich_help_panel="Per-donor analysis",
            help=(
                "Analyze each donor independently. Requires --unit and canonical donor_id; "
                "standalone legacy tables may use sample instead."
            ),
        ),
    ] = None,
    unit: Annotated[
        AnalysisUnitChoice | None,
        typer.Option(
            "--unit",
            rich_help_panel="Per-donor analysis",
            help="With --scope per-donor, test SNVs or features. Peak is an alias for feature.",
        ),
    ] = None,
    dispersion_scope: Annotated[
        DispersionScopeChoice,
        typer.Option(
            "--dispersion-scope",
            rich_help_panel="Per-donor analysis",
            help="With --scope per-donor, fit dispersion across all eligible rows or per donor.",
        ),
    ] = DispersionScopeChoice.per_donor,
    min_donor_observations: Annotated[
        int,
        typer.Option(
            "--min-donor-observations",
            min=1,
            rich_help_panel="Per-donor analysis",
            help="With --scope per-donor, exclude donors below this number of eligible unique SNVs.",
        ),
    ] = 50,
    expected_manifest_sha256: Annotated[
        str | None,
        typer.Option(
            "--expected-manifest-sha256",
            rich_help_panel="Per-donor analysis",
            help="With --scope per-donor, require a locked bundle manifest with this SHA-256 digest.",
        ),
    ] = None,
    capture_offset_mode: Annotated[
        CaptureOffsetModeChoice,
        typer.Option(
            "--capture-offset-mode",
            rich_help_panel="Experimental options",
            help=(
                "Adjust the test for differences in allele capture. By default no adjustment is applied."
            ),
        ),
    ] = CaptureOffsetModeChoice.none,
    capture_offset_file: Annotated[
        str | None,
        typer.Option(
            "--capture-offset-file",
            rich_help_panel="Experimental options",
            help="Sidecar TSV supplying per-indel eta_capture_offset (and optional se_log_eta) for --capture-offset-mode sidecar.",
        ),
    ] = None,
    capture_offset_value: Annotated[
        float | None,
        typer.Option(
            "--capture-offset-value",
            rich_help_panel="Experimental options",
            help="Numeric eta (> 0) for --capture-offset-mode fixed-eta or log(eta) for fixed-log-eta.",
        ),
    ] = None,
    experimental_context_calibration: Annotated[
        bool,
        typer.Option(
            "--experimental-context-calibration",
            rich_help_panel="Experimental options",
            help=(
                f"[{EXPERIMENTAL_BANNER}] Enable experimental context-aware Beta-Binomial "
                "null centering and predictive dispersion calibration for 1-20 bp indels "
                "and canonical 1:1 SNPs."
            ),
        ),
    ] = False,
    reference: Annotated[
        str | None,
        typer.Option(
            "--reference",
            rich_help_panel="Experimental options",
            help="Indexed reference FASTA (.fai required) for --experimental-context-calibration.",
        ),
    ] = None,
    calibration_mode: Annotated[
        ContextCalibrationModeChoice | None,
        typer.Option(
            "--calibration-mode",
            rich_help_panel="Experimental options",
            help=(
                "Context calibration mode for --experimental-context-calibration: "
                "'matched-control' (requires --matched-control-counts) or 'loco-in-assay'."
            ),
        ),
    ] = None,
    matched_control_counts: Annotated[
        str | None,
        typer.Option(
            "--matched-control-counts",
            rich_help_panel="Experimental options",
            help=("Matched gDNA or ChIP Input count TSV for --calibration-mode matched-control."),
        ),
    ] = None,
    anchor_dispersion_counts: Annotated[
        str | None,
        typer.Option(
            "--anchor-dispersion-counts",
            rich_help_panel="Experimental options",
            help=(
                "Optional canonical 1:1 SNP count TSV used to anchor target-assay "
                "Beta-Binomial dispersion under --experimental-context-calibration."
            ),
        ),
    ] = None,
    numeric_policy: Annotated[
        NumericPolicyChoice,
        typer.Option(
            "--numeric-policy",
            help=(
                "Arithmetic policy for single dispersion. Defaults to centered with "
                "automatic fallback to wide when inapplicable; use original-csv for "
                "legacy compatibility."
            ),
        ),
    ] = NumericPolicyChoice.centered,
    fixed_family_fdr: Annotated[
        bool,
        typer.Option(
            "--fixed-family-fdr",
            rich_help_panel="Experimental options",
            help=(
                "Retain < min_count hypotheses in the Benjamini-Hochberg multiplicity "
                "family with pval=1.0 under --experimental-context-calibration."
            ),
        ),
    ] = False,
) -> None:
    """Test allelic imbalance in bulk or per-donor counts."""
    if scope is None:
        # Compare parameter sources so explicit defaults are never silently ignored.
        for name in (
            "unit",
            "dispersion_scope",
            "min_donor_observations",
            "expected_manifest_sha256",
        ):
            source = ctx.get_parameter_source(name)
            if source is not None and source.name == "COMMANDLINE":
                raise typer.BadParameter(
                    "Requires --scope per-donor and --unit snv, feature or peak.",
                    param_hint="--" + name.replace("_", "-"),
                )
    elif unit is None:
        raise typer.BadParameter(
            "Choose --unit snv, feature or peak.", param_hint="--scope per-donor"
        )

    policy_source = ctx.get_parameter_source("numeric_policy")
    explicit_numeric_policy = policy_source is not None and policy_source.name == "COMMANDLINE"
    has_exp_opts = (
        experimental_context_calibration
        or reference is not None
        or calibration_mode is not None
        or matched_control_counts is not None
        or anchor_dispersion_counts is not None
        or fixed_family_fdr
    )
    if (
        explicit_numeric_policy
        and numeric_policy == NumericPolicyChoice.centered
        and (
            has_exp_opts
            or model == AnalysisModelChoice.linear
            or capture_offset_mode != CaptureOffsetModeChoice.none
        )
    ):
        raise typer.BadParameter(
            "Centered arithmetic requires single dispersion without offsets or context calibration."
        )
    if has_exp_opts:
        try:
            run_ai_analysis(
                count_file=counts,
                min_count=min,
                model=model.value if model is not None else None,
                pseudocount=pseudocount,
                phased=phased,
                out_file=out_file,
                region_col=region_col,
                groupby=groupby,
                per_variant=per_variant,
                scope=scope.value if scope is not None else None,
                unit=unit.value if unit is not None else None,
                dispersion_scope=dispersion_scope.value,
                min_donor_observations=min_donor_observations,
                expected_manifest_sha256=expected_manifest_sha256,
                capture_offset_mode=capture_offset_mode.value,
                capture_offset_file=capture_offset_file,
                capture_offset_value=capture_offset_value,
                experimental_context_calibration=experimental_context_calibration,
                reference=reference,
                calibration_mode=calibration_mode.value if calibration_mode is not None else None,
                matched_control_counts=matched_control_counts,
                anchor_dispersion_counts=anchor_dispersion_counts,
                fixed_family_fdr=fixed_family_fdr,
            )
        except (ValueError, OSError) as exc:
            msg = str(exc)
            if phased and "--phased requires" in msg:
                raise typer.BadParameter(msg, param_hint="--phased") from exc
            raise typer.BadParameter(msg) from exc
        return

    try:
        run_ai_analysis(
            count_file=counts,
            **({"numeric_policy": numeric_policy.value} if explicit_numeric_policy else {}),
            min_count=min,
            model=model.value if model is not None else None,
            pseudocount=pseudocount,
            phased=phased,
            out_file=out_file,
            region_col=region_col,
            groupby=groupby,
            per_variant=per_variant,
            scope=scope.value if scope is not None else None,
            unit=unit.value if unit is not None else None,
            dispersion_scope=dispersion_scope.value,
            min_donor_observations=min_donor_observations,
            expected_manifest_sha256=expected_manifest_sha256,
            capture_offset_mode=capture_offset_mode.value,
            capture_offset_file=capture_offset_file,
            capture_offset_value=capture_offset_value,
        )
    except (ValueError, OSError) as exc:
        msg = str(exc)
        if phased and "--phased requires" in msg:
            raise typer.BadParameter(msg, param_hint="--phased") from exc
        raise typer.BadParameter(msg) from exc
    except RuntimeError as exc:
        # Rust reports input/policy validation failures as RuntimeError; preserve
        # genuine internal or missing-extension RuntimeErrors.
        msg = str(exc)
        if phased and "--phased requires" in msg:
            raise typer.BadParameter(msg, param_hint="--phased") from exc
        if "centered diagnostic " in msg or "Centered arithmetic " in msg:
            raise typer.BadParameter(msg, param_hint="--numeric-policy") from exc
        if any(marker in msg for marker in _ANALYSIS_USER_RUNTIME_MARKERS):
            raise typer.BadParameter(msg) from exc
        raise


_SC_PHASE_HELP = (
    "By default use phasing when all retained heterozygotes are phased (0|1 or 1|0). "
    "Mixed or unphased genotypes use the unphased model. "
    "--phased requires phased genotypes. --unphased ignores phase."
)


@app.command(cls=GroupedHelpCommand)
def find_imbalance_sc(
    counts: Annotated[str, typer.Argument(help="Single-cell allele counts in H5AD format.")],
    bc_map: Annotated[
        str,
        typer.Argument(help="Two-column TSV with one cell barcode and its group per line."),
    ],
    min: Annotated[
        int | None,
        typer.Option(
            "--min",
            "--min_count",
            help="Minimum allele count per region for measuring imbalance. (Default: 10)",
        ),
    ] = None,
    pseudocount: Annotated[
        int | None,
        typer.Option(
            "-p",
            "--ps",
            "--pseudo",
            "--pseudocount",
            help="Pseudocount added when measuring allelic imbalance. (Default: 1)",
        ),
    ] = None,
    sample: Annotated[
        str | None,
        typer.Option(
            "--sample",
            "--samp",
            "-s",
            help="Select the genotype sample. Required when the count file contains multiple samples.",
        ),
    ] = None,
    groups: Annotated[
        list[str] | None,
        typer.Option(
            "--groups",
            "--group",
            "--celltypes",
            "--g",
            help="Specific groups in barcode file/bc_map to analyze allelic imbalance in. Uses all groups in barcode file/bc_map by default.",
        ),
    ] = None,
    phased: Annotated[
        bool | None,
        typer.Option(
            "--phased/--unphased",
            help=_SC_PHASE_HELP,
        ),
    ] = None,
    out_file: Annotated[
        str | None,
        typer.Option(
            "--out_file",
            "--outfile",
            "--output",
            "--out",
            "-o",
            help="Output file for analysis. Defaults to ai_results_[GROUP].tsv",
        ),
    ] = None,
    z_cutoff: Annotated[
        float | None,
        typer.Option(
            "-z",
            "--z_cutoff",
            "--zscore_cutoff",
            "--remove_outliers",
            "--remove_extreme",
            "--z_boundary",
            "--zscore_boundary",
            "--zcore_boundary",
            help="Remove SNPs and associated regions whose counts exceed Z-Score cutoff. (Default: None)",
        ),
    ] = None,
) -> None:
    """Test allelic imbalance within each group of cells."""
    try:
        from .run_analysis_sc import run_ai_analysis_sc
    except (ImportError, ModuleNotFoundError) as error:
        raise typer.BadParameter("Single-cell analysis requires: pip install wasp2") from error

    try:
        run_ai_analysis_sc(
            count_file=counts,
            bc_map=bc_map,
            min_count=min,
            pseudocount=pseudocount,
            phase=phased,
            sample=sample,
            groups=groups,
            out_file=out_file,
            z_cutoff=z_cutoff,
        )
    except (ValueError, KeyError) as exc:
        raise typer.BadParameter(str(exc)) from exc


@app.command(cls=GroupedHelpCommand)
def compare_imbalance(
    ctx: typer.Context,
    counts: Annotated[str, typer.Argument(help="Single-cell allele counts in H5AD format.")],
    bc_map: Annotated[
        str,
        typer.Argument(help="Two-column TSV with one cell barcode and its group per line."),
    ],
    min: Annotated[
        int | None,
        typer.Option(
            "--min",
            "--min_count",
            help="Minimum allele count for measuring imbalance. (Default: 10)",
        ),
    ] = None,
    pseudocount: Annotated[
        int | None,
        typer.Option(
            "-p",
            "--ps",
            "--pseudo",
            "--pseudocount",
            help="Pseudocount added when measuring allelic imbalance. (Default: 1)",
        ),
    ] = None,
    sample: Annotated[
        str | None,
        typer.Option(
            "--sample",
            "--samp",
            "-s",
            help="Select the genotype sample. Required when the count file contains multiple samples.",
        ),
    ] = None,
    groups: Annotated[
        list[str] | None,
        typer.Option(
            "--groups",
            "--group",
            "--celltypes",
            "--g",
            help="Specific groups in barcode file/bc_map to compare allelic imbalance between. If providing input, requires a minimum of 2 groups. Uses all group combinations by default.",
        ),
    ] = None,
    phased: Annotated[
        bool | None,
        typer.Option(
            "--phased/--unphased",
            help=_SC_PHASE_HELP,
        ),
    ] = None,
    out_file: Annotated[
        str | None,
        typer.Option(
            "--out_file",
            "--outfile",
            "--output",
            "--out",
            "-o",
            help="Output file for comparisons. Defaults to ai_results_[GROUP1]_[GROUP2].tsv",
        ),
    ] = None,
    z_cutoff: Annotated[
        float | None,
        typer.Option(
            "-z",
            "--z_cutoff",
            "--zscore_cutoff",
            "--remove_outliers",
            "--remove_extreme",
            "--z_boundary",
            "--zscore_boundary",
            "--zcore_boundary",
            help="Remove SNPs and associated regions whose counts exceed Z-Score cutoff. (Default: None)",
        ),
    ] = None,
    numeric_policy: Annotated[
        NumericPolicyChoice,
        typer.Option(
            "--numeric-policy",
            help=(
                "Defaults to centered for single-marker features with positive adjusted "
                "counts (<= 65,535 combined votes), falling back automatically otherwise. "
                "Use original-csv for legacy compatibility."
            ),
        ),
    ] = NumericPolicyChoice.centered,
) -> None:
    """Compare allelic imbalance between groups of cells."""
    try:
        from .run_compare_ai import run_ai_comparison
    except (ImportError, ModuleNotFoundError) as error:
        raise typer.BadParameter("Single-cell comparison requires: pip install wasp2") from error

    policy_source = ctx.get_parameter_source("numeric_policy")
    explicit_numeric_policy = policy_source is not None and policy_source.name == "COMMANDLINE"
    try:
        run_ai_comparison(
            count_file=counts,
            numeric_policy=numeric_policy.value if explicit_numeric_policy else None,
            bc_map=bc_map,
            min_count=min,
            pseudocount=pseudocount,
            phase=phased,
            sample=sample,
            groups=groups,
            out_file=out_file,
            z_cutoff=z_cutoff,
        )
    except (ValueError, KeyError) as exc:
        raise typer.BadParameter(str(exc)) from exc
