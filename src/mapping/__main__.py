from enum import Enum
from typing import Annotated

import typer

from wasp2.cli import GroupedHelpCommand, create_version_callback, verbosity_callback
from wasp2.combinatorics_indels import (
    DEFAULT_INDEL_INSERT_QUAL,
    DEFAULT_MAX_INDEL_LEN,
    SCHEMA_COMBINATORICS_BUNDLE_V1,
    run_combinatorics_filter_remapped,
    run_combinatorics_make_reads,
)
from wasp2.samples import normalize_names

from .run_mapping import run_make_remap_reads, run_wasp_filt


class VariantModeChoice(str, Enum):
    snv = "snv"
    indel = "indel"
    joint = "joint"


class IndelConstructorChoice(str, Enum):
    twin5p = "twin5p"
    shared_footprint = "shared-footprint"


class IndelBackgroundPolicyChoice(str, Enum):
    marginalized = "marginalized"
    robust_agreement = "robust-agreement"
    maximized = "maximized"


class IndelCaptureSupplementChoice(str, Enum):
    none = "none"
    focal_patch = "focal-patch"
    focal_patch_v2 = "focal-patch-v2"


def _get_mapping_deps() -> dict[str, str]:
    """Get mapping-specific dependency versions."""
    import polars
    import pysam

    return {"polars": polars.__version__, "pysam": pysam.__version__}


_version_callback = create_version_callback(_get_mapping_deps)

app = typer.Typer(
    pretty_exceptions_short=False,
    rich_markup_mode="rich",
    help="[bold]WASP2 Mapping[/bold] - Generate and filter remapped reads for allele-specific analysis.",
    epilog="[dim]Example: wasp2-map make-reads sample.bam variants.vcf.gz --variants joint --reference ref.fa --fastq-r1 r1.fq --fastq-r2 r2.fq -o remap_dir/[/dim]",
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
    """WASP2 read mapping commands for allele swapping and filtering."""
    verbosity_callback(verbose, quiet)


@app.command(cls=GroupedHelpCommand)
def make_reads(
    ctx: typer.Context,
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
                "Accepts comma delimited string, or file with one sample per line"
            ),
        ),
    ] = None,
    out_dir: Annotated[
        str | None,
        typer.Option(
            "--out_dir", "--outdir", "--out", "-o", help="Output directory for data to be remapped"
        ),
    ] = None,
    temp_loc: Annotated[
        str | None,
        typer.Option(
            "--temp_loc",
            "--temp",
            "-t",
            help=(
                "Directory for keeping intermediary files. "
                "Defaults to removing intermediary files using temp directory"
            ),
        ),
    ] = None,
    out_json: Annotated[
        str | None,
        typer.Option(
            "--out_json",
            "--json",
            "--outjson",
            "-j",
            help=(
                "Output json containing wasp file info to this file instead of default. "
                "Defaults to [BAM_PREFIX]_wasp_data_files.json"
            ),
        ),
    ] = None,
    variant_mode: Annotated[
        VariantModeChoice,
        typer.Option(
            "--variants",
            help=(
                "Analyze SNVs, indels up to 20 bp, or both (joint; requires phased "
                "heterozygous SNVs 0|1 or 1|0)."
            ),
        ),
    ] = VariantModeChoice.snv,
    reference: Annotated[
        str | None,
        typer.Option(
            "--reference",
            help="Indexed reference FASTA (.fai required) for --variants indel or --variants joint.",
        ),
    ] = None,
    fastq_r1: Annotated[
        str | None,
        typer.Option(
            "--fastq-r1",
            help="Original R1 FASTQ (.fq or .fq.gz) for --variants {indel, joint} (paired-end or single-end).",
        ),
    ] = None,
    fastq_r2: Annotated[
        str | None,
        typer.Option(
            "--fastq-r2",
            help="Original paired-end R2 FASTQ (.fq or .fq.gz) for --variants {indel, joint} (omit for single-end).",
        ),
    ] = None,
    bam_unclipped_fallback: Annotated[
        bool,
        typer.Option(
            "--bam-unclipped-fallback",
            rich_help_panel="Advanced mapping options",
            help=(
                "Allow BAM-only unclipped template reconstruction when --fastq-r1/--fastq-r2 are "
                "omitted (hard-clipped or missing-mate indel templates fail closed)."
            ),
        ),
    ] = False,
    indel_constructor: Annotated[
        IndelConstructorChoice,
        typer.Option(
            "--indel-constructor",
            rich_help_panel="Advanced mapping options",
            help=(
                "Choose how to reconstruct reads around indels. The default preserves read length. The alternative trims reads to the shared sequence span."
            ),
        ),
    ] = IndelConstructorChoice.twin5p,
    indel_background_policy: Annotated[
        IndelBackgroundPolicyChoice,
        typer.Option(
            "--indel-background-policy",
            rich_help_panel="Advanced mapping options",
            help=("Choose how to combine evidence across possible neighboring genotypes."),
        ),
    ] = IndelBackgroundPolicyChoice.marginalized,
    mask_snvs_bed: Annotated[
        str | None,
        typer.Option(
            "--mask-snvs-bed",
            rich_help_panel="Advanced mapping options",
            help=(
                "Optional 0-based BED of held-out validating SNPs to IUPAC-mask symmetrically on "
                "all target paths in --variants {indel, joint}."
            ),
        ),
    ] = None,
    indel_capture_supplement: Annotated[
        IndelCaptureSupplementChoice,
        typer.Option(
            "--indel-capture-supplement",
            help=(
                "Rescue missed or clipped paired-end reads at indels from --fastq-r1/--fastq-r2 "
                "(default: focal-patch-v2 for paired FASTQs; disabled for single-end or --bam-unclipped-fallback)."
            ),
        ),
    ] = IndelCaptureSupplementChoice.focal_patch_v2,
    bwa_bin: Annotated[
        str | None,
        typer.Option(
            "--bwa-bin",
            rich_help_panel="Advanced mapping options",
            help="Explicit `bwa` binary path when `--indel-capture-supplement focal-patch` is enabled.",
        ),
    ] = None,
    is_paired: Annotated[
        bool | None,
        typer.Option(
            "--paired/--single",
            help="Reads are paired-end or single-end. Auto-detected from BAM by default.",
        ),
    ] = None,
    is_phased: Annotated[
        bool | None,
        typer.Option(
            "--phased/--unphased",
            help=(
                "By default use supported genotype phase information (--variants joint requires "
                "phased het SNVs 0|1 or 1|0). --phased requires phased heterozygotes throughout "
                "the selected donor input, including unmasked backgrounds. --unphased treats "
                "heterozygotes independently and requires single-sample SNV mode."
            ),
        ),
    ] = None,
    include_indels: Annotated[
        bool,
        typer.Option(
            "--indels/--snps-only",
            hidden=True,
            help=(
                "Legacy flag: prefer `--variants {snv, indel, joint}`. "
                "When `--indels` is passed with `--reference`, routes to `--variants joint`."
            ),
        ),
    ] = False,
    max_indel_len: Annotated[
        int | None,
        typer.Option(
            "--max-indel-len",
            help=(
                "Maximum indel length in bases, from 1 to 20 for indel and joint modes (default 20)."
            ),
            min=1,
        ),
    ] = None,
    biallelic_only: Annotated[
        bool,
        typer.Option(
            "--biallelic-only/--include-multiallelic",
            help=(
                "Keep only biallelic SNVs, dropping multi-allelic sites "
                "(bcftools -m2 -M2 equivalent). Default."
            ),
        ),
    ] = True,
    insert_qual: Annotated[
        int | None,
        typer.Option(
            "--insert-qual",
            rich_help_panel="Advanced mapping options",
            help=(
                "Phred quality for inferred extension bases (defaults to 20 in --variants {indel, joint} "
                "and 30 in --variants snv)."
            ),
            min=0,
            max=60,
        ),
    ] = None,
    max_seqs: Annotated[
        int,
        typer.Option(
            "--max-seqs",
            help=(
                "Maximum alternate sequences per read or pair. If the limit is exceeded, "
                "single-sample SNV mapping skips the read or pair. Multi-sample SNV mapping "
                "keeps the first swaps in allele order, independent of sample order."
            ),
            min=1,
        ),
    ] = 64,
    threads: Annotated[
        int, typer.Option("--threads", help="Number of threads for alignment processing.", min=1)
    ] = 1,
) -> None:
    """Generate reads with swapped alleles for remapping."""
    effective_mode = variant_mode.value
    if include_indels and effective_mode == "snv":
        if reference is not None:
            effective_mode = "joint"
        else:
            raise typer.BadParameter(
                "Use `--variants joint --reference <ref.fa>` (with `--fastq-r1/--fastq-r2` or "
                "`--bam-unclipped-fallback`) for indel remapping.",
                param_hint="--indels",
            )

    if effective_mode in ("indel", "joint"):
        supp_source = ctx.get_parameter_source("indel_capture_supplement")
        explicit_supp = (
            None
            if getattr(supp_source, "name", None) in (None, "DEFAULT")
            else indel_capture_supplement.value
        )
        try:
            run_combinatorics_make_reads(
                bam_file=bam,
                variant_file=variants,
                reference=reference,
                variants_mode=effective_mode,
                samples=samples,
                out_dir=out_dir,
                out_json=out_json,
                fastq_r1=fastq_r1,
                fastq_r2=fastq_r2,
                bam_unclipped_fallback=bam_unclipped_fallback,
                indel_constructor=indel_constructor.value,
                indel_background_policy=indel_background_policy.value,
                max_indel_len=DEFAULT_MAX_INDEL_LEN if max_indel_len is None else max_indel_len,
                insert_qual=DEFAULT_INDEL_INSERT_QUAL if insert_qual is None else insert_qual,
                max_seqs=max_seqs,
                threads=threads,
                mask_snvs_bed=mask_snvs_bed,
                indel_capture_supplement=explicit_supp,
                bwa_bin=bwa_bin,
                is_paired=is_paired,
                is_phased=is_phased,
            )
        except (ValueError, OSError) as exc:
            raise typer.BadParameter(str(exc)) from exc
        except ImportError as exc:
            if "pgenlib" in str(exc):
                raise typer.BadParameter(str(exc)) from exc
            raise
        return

    try:
        run_make_remap_reads(
            bam_file=bam,
            variant_file=variants,
            samples=normalize_names(samples),
            out_dir=out_dir,
            temp_loc=temp_loc,
            out_json=out_json,
            is_paired=is_paired,
            is_phased=is_phased,
            include_indels=False,
            max_indel_len=10 if max_indel_len is None else max_indel_len,
            biallelic_only=biallelic_only,
            insert_qual=30 if insert_qual is None else insert_qual,
            max_seqs=max_seqs,
            threads=threads,
        )
    except (ValueError, OSError) as exc:
        raise typer.BadParameter(str(exc)) from exc
    except ImportError as exc:
        if "pgenlib" in str(exc):
            raise typer.BadParameter(str(exc)) from exc
        raise


@app.command(cls=GroupedHelpCommand)
def filter_remapped(
    remapped_bam: Annotated[str, typer.Argument(help="remapped BAM File")],
    to_remap_bam: Annotated[
        str | None, typer.Argument(help="to_remap_bam used to generate swapped alleles")
    ] = None,
    keep_bam: Annotated[
        str | None, typer.Argument(help="BAM containing reads that were not remapped")
    ] = None,
    wasp_data_json: Annotated[
        str | None,
        typer.Option(
            "--wasp_data_json",
            "--wasp-data-json",
            "--json",
            "-j",
            help="Read the mapping settings and input paths saved by make-reads.",
        ),
    ] = None,
    out_bam: Annotated[
        str | None,
        typer.Option(
            "--out_bam",
            "--outbam",
            "--out",
            "-o",
            help="Write filtered alignments to this BAM file.",
        ),
    ] = None,
    remap_keep_bam: Annotated[
        str | None,
        typer.Option(
            "--remap_keep_bam", help="Also write the retained remapped alignments to this BAM file."
        ),
    ] = None,
    remap_keep_file: Annotated[
        str | None,
        typer.Option(
            "--remap_keep_file", help="Also write the names of retained reads to this text file."
        ),
    ] = None,
    indel_constructor: Annotated[
        IndelConstructorChoice | None,
        typer.Option(
            "--indel-constructor",
            rich_help_panel="Advanced mapping options",
            help="Verify that the indel reconstruction method matches the one saved by make-reads.",
        ),
    ] = None,
    indel_background_policy: Annotated[
        IndelBackgroundPolicyChoice | None,
        typer.Option(
            "--indel-background-policy",
            rich_help_panel="Advanced mapping options",
            help=("Choose how to combine evidence across possible neighboring genotypes."),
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
    v7a_repeat_completion: Annotated[
        bool | None,
        typer.Option(
            "--v7a-repeat-completion/--no-v7a-repeat-completion",
            hidden=True,
            help=(
                "Zero-subprocess spaced exact-block paired-anchor repeat "
                "competitor-search completion across Q_obs, Q_cf(b), and Q_red(b)."
            ),
        ),
    ] = None,
    complete_repeat_searches: Annotated[
        bool,
        typer.Option(
            "--complete-repeat-searches/--no-complete-repeat-searches",
            rich_help_panel="Experimental options",
            help=(
                "Run a second BWA search for unresolved repeat placements. This search is heuristic."
            ),
        ),
    ] = False,
    bwa_index: Annotated[
        str | None,
        typer.Option(
            "--bwa-index",
            rich_help_panel="Experimental options",
            help="Optional BWA index prefix for --complete-repeat-searches (defaults to Step 1 --reference).",
        ),
    ] = None,
    alt_file: Annotated[
        str | None,
        typer.Option(
            "--alt-file",
            rich_help_panel="Advanced mapping options",
            help=(
                "Optional GRCh38 .alt SAM file for strict ALT-contig decoy projection "
                "in --variants indel or --variants joint bundles "
                "(auto-discovers <reference>.alt when present)."
            ),
        ),
    ] = None,
    threads: Annotated[
        int, typer.Option("--threads", help="Number of threads for alignment processing.", min=1)
    ] = 1,
    use_rust: Annotated[
        bool,
        typer.Option(
            "--use-rust/--no-rust",
            hidden=True,
            help="Deprecated compatibility option; remapping filtering always requires Rust.",
        ),
    ] = True,
    same_locus_slop: Annotated[
        int,
        typer.Option(
            "--same-locus-slop",
            rich_help_panel="Advanced mapping options",
            help=("Allow this many bases of displacement when checking SNV remapping."),
            min=0,
        ),
    ] = 0,
) -> None:
    """Filter reads after remapping to reduce allele-dependent mapping bias."""
    if not use_rust:
        raise typer.BadParameter(
            "--no-rust is no longer supported; remapping filtering always requires Rust.",
            param_hint="--no-rust",
        )
    if wasp_data_json is not None:
        import json
        from pathlib import Path

        jp = Path(wasp_data_json)
        if not jp.is_file():
            raise typer.BadParameter(
                f"WASP data JSON not found: {wasp_data_json}",
                param_hint="--wasp-data-json",
            )
        try:
            meta = json.loads(jp.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise typer.BadParameter(
                f"Cannot read WASP data JSON {wasp_data_json}: {exc}",
                param_hint="--wasp-data-json",
            ) from exc
        if isinstance(meta, dict) and meta.get("schema") == SCHEMA_COMBINATORICS_BUNDLE_V1:
            try:
                run_combinatorics_filter_remapped(
                    remapped_bam=remapped_bam,
                    wasp_data_json=wasp_data_json,
                    wasp_out_bam=out_bam,
                    remap_keep_bam=remap_keep_bam,
                    remap_keep_file=remap_keep_file,
                    indel_constructor=(
                        indel_constructor.value if indel_constructor is not None else None
                    ),
                    indel_background_policy=(
                        indel_background_policy.value
                        if indel_background_policy is not None
                        else None
                    ),
                    emit_haplotype_inferred=emit_haplotype_inferred,
                    v7a_repeat_completion=v7a_repeat_completion,
                    complete_repeat_searches=complete_repeat_searches,
                    bwa_index=bwa_index,
                    alt_file=alt_file,
                    threads=threads,
                )
            except (ValueError, OSError) as exc:
                raise typer.BadParameter(str(exc)) from exc
            return

    if alt_file is not None:
        raise typer.BadParameter(
            "--alt-file is only supported with --variants indel or --variants joint bundles "
            "(not SNV remapping bundles or positional BAM inputs).",
            param_hint="--alt-file",
        )

    try:
        run_wasp_filt(
            remapped_bam,
            to_remap_bam=to_remap_bam,
            keep_bam=keep_bam,
            wasp_out_bam=out_bam,
            remap_keep_bam=remap_keep_bam,
            remap_keep_file=remap_keep_file,
            wasp_data_json=wasp_data_json,
            threads=threads,
            use_rust=use_rust,
            same_locus_slop=same_locus_slop,
        )
    except (ValueError, OSError) as exc:
        raise typer.BadParameter(str(exc)) from exc
