from enum import Enum
from typing import Annotated

import typer

from wasp2.cli import GroupedHelpCommand, create_version_callback, verbosity_callback
from wasp2.combinatorics_indels import DEFAULT_MAX_INDEL_LEN, run_combinatorics_count_variants
from wasp2.contigs import ContigMismatchError
from wasp2.samples import normalize_names

from .run_counting import run_count_variants
from .run_counting_cohort import run_count_cohort

BACKGROUND_HELP = (
    "Indexed donor VCF/BCF for ordinary BAMs in indel or joint mode. Defaults to the "
    "input VCF. For a target panel, supply the full donor VCF with homozygous ALT "
    "and neighboring indels. Missing variants can bias counts."
)


class AnalysisUnitChoice(str, Enum):
    snv = "snv"
    feature = "feature"
    peak = "peak"


class VariantModeChoice(str, Enum):
    snv = "snv"
    indel = "indel"
    joint = "joint"


class AdmissionModeChoice(str, Enum):
    expanded_1b = "expanded-1b"
    common_support_1a = "common-support-1a"


class DedupScopeChoice(str, Enum):
    auto = "auto"
    per_region = "per-region"
    per_target = "per-target"


def _get_counting_deps() -> dict[str, str]:
    """Get counting-specific dependency versions."""
    import polars
    import pysam

    return {"polars": polars.__version__, "pysam": pysam.__version__}


_version_callback = create_version_callback(_get_counting_deps)

app = typer.Typer(
    pretty_exceptions_short=False,
    rich_markup_mode="rich",
    help="[bold]WASP2 Counting[/bold] - Count alleles at variant positions in BAM files.",
    epilog="[dim]Example: wasp2-count count-variants sample_wasp_filt.bam variants.vcf.gz --variants joint --reference ref.fa -o counts.tsv[/dim]",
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
    """WASP2 allele counting commands."""
    verbosity_callback(verbose, quiet)


@app.command(cls=GroupedHelpCommand)
def count_variants(
    bam: Annotated[str, typer.Argument(help="BAM file")],
    variants: Annotated[str, typer.Argument(help="Variant file (VCF, VCF.GZ, BCF, or PGEN)")],
    samples: Annotated[
        list[str] | None,
        typer.Option(
            "--samples",
            "--sample",
            "--samps",
            "-s",
            help=(
                "One or more samples to use in variant file. "
                "Accepts comma delimited string "
                "or file with one sample per line"
            ),
        ),
    ] = None,
    region_file: Annotated[
        str | None,
        typer.Option(
            "--region",
            "--regions",
            "--region_file",
            "--regions_file",
            "-r",
            help=(
                "Only use variants overlapping regions in file. "
                "Accepts BED, MACS2 .(narrow/broad)Peak, GTF, or GFF3 files."
            ),
        ),
    ] = None,
    out_file: Annotated[
        str | None,
        typer.Option(
            "--out_file",
            "--outfile",
            "--out",
            "-o",
            help=("Output file for counts. Defaults to counts.tsv"),
        ),
    ] = None,
    temp_loc: Annotated[
        str | None,
        typer.Option(
            "--temp_loc",
            "--temp",
            "-t",
            help=("Keep intermediate files in this directory. By default they are removed."),
        ),
    ] = None,
    variant_mode: Annotated[
        VariantModeChoice,
        typer.Option(
            "--variants",
            help=("Analyze SNVs, indels up to 20 bp, or both (joint)."),
        ),
    ] = VariantModeChoice.snv,
    reference: Annotated[
        str | None,
        typer.Option(
            "--reference",
            help="Indexed reference FASTA (.fai required) for --variants indel or --variants joint.",
        ),
    ] = None,
    background_vcf: Annotated[
        str | None,
        typer.Option(
            "--background-vcf", help=BACKGROUND_HELP, rich_help_panel="Advanced counting options"
        ),
    ] = None,
    admission_mode: Annotated[
        AdmissionModeChoice,
        typer.Option(
            "--admission-mode",
            rich_help_panel="Advanced counting options",
            hidden=True,
            help=(
                "Certified BAMs only. Select retained direct evidence. "
                "'expanded-1b' (default) includes all admitted observations. "
                "'common-support-1a' restricts counts to shared support. Both appear in the sidecar."
            ),
        ),
    ] = AdmissionModeChoice.expanded_1b,
    emit_capture_offset: Annotated[
        str | None,
        typer.Option(
            "--emit-capture-offset",
            rich_help_panel="Experimental options",
            help=(
                "Write adjusted estimates to the companion table using a calibration JSON file or a positive capture ratio. Raw counts stay unchanged."
            ),
        ),
    ] = None,
    emit_haplotype_inferred: Annotated[
        bool,
        typer.Option(
            "--emit-haplotype-inferred/--no-emit-haplotype-inferred",
            rich_help_panel="Experimental options",
            help=(
                "Record evidence inferred from neighboring phased variants separately from direct allele counts."
            ),
        ),
    ] = False,
    max_indel_len: Annotated[
        int | None,
        typer.Option(
            "--max-indel-len",
            help="Maximum indel length in bases, from 1 to 20 for indel and joint modes (default 20).",
            min=1,
        ),
    ] = None,
    dedup_scope: Annotated[
        DedupScopeChoice,
        typer.Option(
            "--dedup-scope",
            rich_help_panel="Advanced counting options",
            help=(
                "Original-fragment deduplication scope in --variants {indel, joint}: "
                "'auto' (default: 'per-region' when --region is given so 1 fragment contributes <=1 "
                "count per region across SNPs+indels, else 'per-target'), 'per-region', or 'per-target'."
            ),
        ),
    ] = DedupScopeChoice.auto,
    mask_snvs_bed: Annotated[
        str | None,
        typer.Option(
            "--mask-snvs-bed",
            help="Optional 0-based BED of held-out validating SNPs matching Step 1 provenance.",
        ),
    ] = None,
    use_region_names: Annotated[
        bool,
        typer.Option(
            "--use_region_names",
            help=(
                "Use region names instead of coordinates. "
                "Names are denoted in fourth column of BED. "
                "Ignored if no name column in file. "
                "Defaults to using coordinates."
            ),
        ),
    ] = False,
    gene_feature: Annotated[
        str | None,
        typer.Option(
            "--gene_feature",
            "--feature",
            "--feat",
            help=(
                "Feature type in gtf/gff3 for counting intersecting SNPs. "
                "Defaults to exon, then transcript, then gene when present."
            ),
        ),
    ] = None,
    gene_attribute: Annotated[
        str | None,
        typer.Option(
            "--gene_attribute",
            "--attribute",
            "--attributes",
            "--attrs",
            "--attr",
            help=(
                "Attribute name from gtf/gff3 attribute column to use as ID. "
                "Defaults to '<feature>_id' in gtf and 'ID' in gff3"
            ),
        ),
    ] = None,
    gene_parent: Annotated[
        str | None,
        typer.Option(
            "--gene_parent",
            "--parent",
            "--parent_feature",
            "--parent_attribute",
            help=(
                "Parent attribute in gtf/gff3 for feature used in counting. "
                "Defaults to 'transcript_id' in gtf and 'Parent' in gff3"
            ),
        ),
    ] = None,
    use_rust: Annotated[
        bool,
        typer.Option(
            "--use-rust/--no-rust",
            hidden=True,
            help=("Retained for compatibility. The native counter is required."),
        ),
    ] = True,
    vcf_bed: Annotated[
        str | None,
        typer.Option("--vcf-bed", help="Optional precomputed VCF bed file to skip vcf_to_bed."),
    ] = None,
    intersect_bed: Annotated[
        str | None,
        typer.Option(
            "--intersect-bed",
            help="Optional precomputed intersect bed file to skip bedtools intersect.",
        ),
    ] = None,
    include_indels: Annotated[
        bool,
        typer.Option(
            "--include-indels/--no-indels",
            hidden=True,
            help=(
                "Legacy flag: prefer `--variants {snv, indel, joint}`. "
                "When passed with `--reference`, routes to `--variants joint`."
            ),
        ),
    ] = False,
    biallelic_only: Annotated[
        bool,
        typer.Option(
            "--biallelic-only/--include-multiallelic",
            help=(
                "Keep only biallelic variants (required for bulk counting). "
                "Multiallelic bulk counting is not supported."
            ),
        ),
    ] = True,
) -> None:
    """Count REF and ALT evidence in a bulk alignment."""
    if not use_rust:
        raise typer.BadParameter(
            "--no-rust is no longer supported; the native Rust counter is required.",
            param_hint="--no-rust",
        )
    if not biallelic_only:
        raise typer.BadParameter(
            "Bulk allele counting requires biallelic variants; "
            "--include-multiallelic is not supported. Normalize and filter the input first.",
            param_hint="--include-multiallelic",
        )
    effective_mode = variant_mode.value
    if include_indels and effective_mode == "snv":
        if reference is not None:
            effective_mode = "joint"
        else:
            raise typer.BadParameter(
                "Use `--variants joint --reference <ref.fa>` to count SNVs and indels.",
                param_hint="--include-indels",
            )

    if effective_mode in ("indel", "joint"):
        try:
            from .direct_counting import certified_header, count_direct_variants

            if not certified_header(bam, background_vcf):
                if (
                    admission_mode != AdmissionModeChoice.expanded_1b
                    or emit_capture_offset
                    or emit_haplotype_inferred
                    or mask_snvs_bed
                ):
                    raise ValueError(
                        "Admission tiers, capture offsets, inferred evidence and masks require a certified BAM"
                    )
                if (
                    not use_rust
                    or not biallelic_only
                    or vcf_bed
                    or intersect_bed
                    or gene_feature
                    or gene_attribute
                    or gene_parent
                ):
                    raise ValueError(
                        "Direct indel counting requires Rust, biallelic targets and VCF input without preprocessing overrides"
                    )
                count_direct_variants(
                    bam,
                    variants,
                    reference,
                    effective_mode,
                    samples,
                    background_vcf,
                    out_file,
                    max_indel_len,
                    regions=region_file,
                    use_region_names=use_region_names,
                    dedup_scope=dedup_scope.value,
                )
                return
            run_combinatorics_count_variants(
                bam_file=bam,
                variant_file=variants,
                reference=reference,
                variants_mode=effective_mode,
                samples=samples,
                region_file=region_file,
                use_region_names=use_region_names,
                out_file=out_file,
                admission_mode=admission_mode.value,
                emit_capture_offset=emit_capture_offset,
                emit_haplotype_inferred=emit_haplotype_inferred,
                max_indel_len=max_indel_len,
                dedup_scope=dedup_scope.value,
                mask_snvs_bed=mask_snvs_bed,
                biallelic_only=biallelic_only,
            )
        except (ValueError, OSError) as exc:
            raise typer.BadParameter(str(exc)) from exc
        return

    if background_vcf is not None:
        raise typer.BadParameter("--background-vcf requires --variants indel or joint")
    try:
        run_count_variants(
            bam_file=bam,
            variant_file=variants,
            region_file=region_file,
            samples=normalize_names(samples),
            use_region_names=use_region_names,
            out_file=out_file,
            temp_loc=temp_loc,
            gene_feature=gene_feature,
            gene_attribute=gene_attribute,
            gene_parent=gene_parent,
            use_rust=use_rust,
            precomputed_vcf_bed=vcf_bed,
            precomputed_intersect=intersect_bed,
            include_indels=False,
            biallelic_only=biallelic_only,
        )
    except (ValueError, OSError) as exc:
        raise typer.BadParameter(str(exc)) from exc
    except ImportError as exc:
        if "pgenlib" in str(exc):
            raise typer.BadParameter(str(exc)) from exc
        raise


@app.command(cls=GroupedHelpCommand)
def count_cohort(
    donor_manifest: Annotated[
        str,
        typer.Argument(help="TSV with exactly three columns: donor_id, vcf_sample, bam"),
    ],
    variants: Annotated[str, typer.Argument(help="Indexed cohort VCF.GZ, VCF.BGZ, or BCF")],
    output_dir: Annotated[str, typer.Argument(help="New directory for locked count outputs")],
    unit: Annotated[
        AnalysisUnitChoice,
        typer.Option("--unit", help="Statistical unit: independent SNVs or features."),
    ],
    region_file: Annotated[
        str | None,
        typer.Option(
            "--regions",
            "--region",
            "-r",
            help=("Optional SNV inclusion mask; required feature definitions in feature mode."),
        ),
    ] = None,
    use_region_names: Annotated[
        bool,
        typer.Option(
            "--use-region-names/--use-region-coordinates",
            help="Use the fourth region column as the feature identifier.",
        ),
    ] = True,
) -> None:
    """Count SNV evidence across donors using a sample manifest."""
    try:
        result = run_count_cohort(
            donor_manifest=donor_manifest,
            variant_file=variants,
            output_dir=output_dir,
            unit=unit.value,
            region_file=region_file,
            use_region_names=use_region_names,
        )
    except (FileExistsError, ValueError, OSError) as exc:
        raise typer.BadParameter(str(exc)) from exc
    typer.echo(
        f"Locked {result['donors']} donors and {result['rows']} count rows in "
        f"{result['output_dir']}"
    )


@app.command(cls=GroupedHelpCommand)
def count_variants_sc(
    bam: Annotated[str, typer.Argument(help="BAM file")],
    variants: Annotated[str, typer.Argument(help="Variant file (VCF, VCF.GZ, BCF, or PGEN)")],
    barcodes: Annotated[str, typer.Argument(help="File with one barcode per line. Used as index")],
    samples: Annotated[
        list[str] | None,
        typer.Option(
            "--samples",
            "--sample",
            "--samps",
            "-s",
            help=(
                "One or more samples to use in variant file. "
                "Accepts comma delimited string "
                "or file with one sample per line. "
                "RECOMMENDED TO USE ONE SAMPLE AT A TIME."
            ),
        ),
    ] = None,
    feature_file: Annotated[
        str | None,
        typer.Option(
            "--feature",
            "--features",
            "--feat",
            "-f",
            "--region",
            "--regions",
            "-r",
            help=(
                "Features used in single-cell ATAC experiment. "
                "Only use variants overlapping features in file. "
                "Accepts BED or MACS2 .(narrow/broad)Peak files."
            ),
        ),
    ] = None,
    out_file: Annotated[
        str | None,
        typer.Option(
            "--out_file",
            "--outfile",
            "--out",
            "-o",
            help=(
                "Output file to write Anndata allele counts. "
                "H5ad file format. "
                "Defaults to allele_counts.h5ad"
            ),
        ),
    ] = None,
    temp_loc: Annotated[
        str | None,
        typer.Option(
            "--temp_loc",
            "--temp",
            "-t",
            help=("Keep intermediate files in this directory. By default they are removed."),
        ),
    ] = None,
    biallelic_only: Annotated[
        bool,
        typer.Option(
            "--biallelic-only/--include-multiallelic",
            help=(
                "Keep only biallelic variants (required for single-cell counting). "
                "Multiallelic single-cell counting is not supported."
            ),
        ),
    ] = True,
    variant_mode: Annotated[
        VariantModeChoice,
        typer.Option(
            "--variants",
            help=("Analyze SNVs, indels up to 20 bp, or both (joint)."),
        ),
    ] = VariantModeChoice.snv,
    reference: Annotated[
        str | None,
        typer.Option("--reference", help="Indexed FASTA for ordinary BAMs in indel or joint mode."),
    ] = None,
    background_vcf: Annotated[
        str | None,
        typer.Option(
            "--background-vcf", help=BACKGROUND_HELP, rich_help_panel="Advanced counting options"
        ),
    ] = None,
    include_indels: Annotated[
        bool,
        typer.Option(
            "--indels/--snps-only",
            hidden=True,
            help="Include biallelic indels (equivalent to --variants joint when --variants is 'snv').",
        ),
    ] = False,
    max_indel_len: Annotated[
        int,
        typer.Option(
            "--max-indel-len",
            help="Maximum indel length in bases, from 1 to 20 for indel and joint modes (default 20).",
            min=1,
        ),
    ] = DEFAULT_MAX_INDEL_LEN,
) -> None:
    """Count REF and ALT evidence for each cell barcode."""
    from .run_counting_sc import run_count_variants_sc

    effective_mode = variant_mode.value
    if include_indels and effective_mode == "snv":
        effective_mode = "joint"

    if effective_mode == "snv":
        if background_vcf is not None or reference is not None:
            raise typer.BadParameter(
                "--reference and --background-vcf require --variants indel or joint"
            )
    else:
        from .direct_counting import (
            certified_header,
            count_direct_variants,
            validate_sc_certificate,
        )

        try:
            if not biallelic_only:
                raise ValueError(
                    "Single-cell counting requires biallelic variants; "
                    "--include-multiallelic is not supported."
                )
            certificate = certified_header(bam, background_vcf)
            if not certificate:
                count_direct_variants(
                    bam,
                    variants,
                    reference,
                    effective_mode,
                    samples,
                    background_vcf,
                    out_file,
                    max_indel_len,
                    regions=feature_file,
                    barcode_file=barcodes,
                )
                return
            samples = [
                validate_sc_certificate(
                    bam, variants, certificate, effective_mode, samples, reference
                )
            ]
        except (ValueError, OSError) as exc:
            raise typer.BadParameter(str(exc)) from exc

    try:
        run_count_variants_sc(
            bam_file=bam,
            variant_file=variants,
            barcode_file=barcodes,
            feature_file=feature_file,
            samples=normalize_names(samples),
            out_file=out_file,
            temp_loc=temp_loc,
            biallelic_only=biallelic_only,
            variants_mode=effective_mode,
            include_indels=(effective_mode != "snv"),
            max_indel_len=max_indel_len,
        )
    except (ContigMismatchError, OSError) as exc:
        raise typer.BadParameter(str(exc)) from exc
    except ImportError as exc:
        if "pgenlib" in str(exc):
            raise typer.BadParameter(str(exc)) from exc
        raise
