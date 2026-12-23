"""WASP mapping bias correction pipeline.

Main entry points for running the WASP allele-specific read filtering pipeline
including the unified single-pass mode and traditional multi-pass mode.
"""

from __future__ import annotations

import functools
import json
import os
import shutil
import tempfile
import warnings
from collections.abc import Callable
from pathlib import Path
from typing import Any

from wasp2.cli import warning
from wasp2.contigs import validate_bam_contigs_against_bed

from .filter_remap_reads import filt_remapped_reads, merge_filt_bam
from .intersect_variant_data import (
    intersect_reads,
    process_bam,
    single_sample_snv_to_bed,
    vcf_to_bed,
)
from .make_remap_reads import write_remap_bam

# Import from local scripts
from .wasp_data_files import WaspDataFiles

_SAMTOOLS_MISSING_MSG = (
    "samtools is required for BAM sorting/indexing/merging but was not found on PATH. "
    "Install samtools (e.g., `mamba install -c bioconda samtools`)."
)


def _require_samtools() -> None:
    """Fail fast with an actionable message if samtools is absent from PATH."""
    if shutil.which("samtools") is None:
        raise FileNotFoundError(_SAMTOOLS_MISSING_MSG)


# Unified pipeline - single-pass (3-9x faster than multi-pass)
try:
    from wasp2_rust import unified_make_reads_parallel_py as _unified_parallel
    from wasp2_rust import unified_make_reads_py as _unified_sequential

    UNIFIED_AVAILABLE = True
except ImportError:
    UNIFIED_AVAILABLE = False


def run_make_remap_reads_unified(
    bam_file: str,
    variant_file: str | None = None,
    bed_file: str | None = None,
    samples: str | list[str] | None = None,
    out_dir: str | None = None,
    include_indels: bool = False,
    max_indel_len: int = 10,
    biallelic_only: bool = True,
    max_seqs: int = 64,
    threads: int = 8,
    compression_threads: int = 1,
    use_parallel: bool = True,
    compress_output: bool = True,
) -> dict[str, Any]:
    """
    FAST unified single-pass pipeline for generating remap reads.

    This replaces the multi-pass approach (filter + intersect + remap) with a
    single BAM pass that's ~39x faster:
    - Multi-pass: ~347s (filter ~257s + sort ~20s + intersect ~20s + remap ~50s)
    - Unified: ~9s (single pass with parallel chromosome processing)

    REQUIREMENTS:
    - BAM must be coordinate-sorted
    - For parallel mode, BAM must have index (.bai file)

    NOTE: This produces remap FASTQs only. For the full WASP workflow (which needs
    keep_bam for final merge), use run_make_remap_reads() or run the filter step
    separately.

    Args:
        bam_file: Path to BAM file (coordinate-sorted)
        variant_file: Path to variant file (VCF, VCF.GZ, BCF). Required if bed_file not provided.
        bed_file: Path to pre-existing BED file. If provided, skips VCF conversion.
        samples: Sample(s) to use from variant file. Required if using variant_file.
        out_dir: Output directory for FASTQ files
        include_indels: Include indels in addition to SNPs (only used with variant_file)
        max_indel_len: Maximum indel length (bp) to include (only used with variant_file)
        max_seqs: Maximum haplotype sequences per read pair
        threads: Number of threads for parallel processing
        compression_threads: Threads per FASTQ file for gzip compression
        use_parallel: Use parallel chromosome processing (requires BAM index)

    Returns:
        Dictionary with pipeline statistics including output paths:
        - remap_fq1, remap_fq2: Output FASTQ paths
        - bed_file: BED file used (created or provided)
        - pairs_processed, pairs_with_variants, haplotypes_written, etc.

    Examples:
        With VCF (converts to BED automatically)::

            stats = run_make_remap_reads_unified(
                bam_file="input.bam", variant_file="variants.vcf.gz", samples=["NA12878"], threads=8
            )

        With pre-existing BED (faster, skips conversion)::

            stats = run_make_remap_reads_unified(
                bam_file="input.bam", bed_file="variants.bed", threads=8
            )
    """
    if not UNIFIED_AVAILABLE:
        raise ImportError("Unified pipeline requires wasp2_rust module")

    # Validate inputs
    if bed_file is None and variant_file is None:
        raise ValueError("Must provide either variant_file or bed_file")

    if bed_file is None:
        # Need to convert VCF to BED
        if samples is None:
            raise ValueError("samples parameter is required when using variant_file")
        if isinstance(samples, str):
            samples = [samples]
        if len(samples) > 1:
            raise ValueError(
                "Unified pipeline currently supports single sample only. "
                "Use run_make_remap_reads() for multi-sample."
            )

    # Setup output paths
    if out_dir is None:
        out_dir = str(Path(bam_file).parent)
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    bam_prefix = Path(bam_file).stem

    # Determine BED file path
    if bed_file is None:
        # Create BED from VCF
        assert isinstance(samples, list) and variant_file is not None  # validated above
        bed_file = f"{out_dir}/{bam_prefix}_{samples[0]}_het_only.bed"
        print("Step 1/2: Converting variants to BED...")
        if include_indels:
            vcf_to_bed(
                vcf_file=variant_file,
                out_bed=bed_file,
                samples=samples,
                include_indels=include_indels,
                max_indel_len=max_indel_len,
                biallelic_only=biallelic_only,
            )
        else:
            single_sample_snv_to_bed(str(variant_file), bed_file, samples[0], None, biallelic_only)
        step_prefix = "Step 2/2"
    else:
        # Use provided BED file
        if not os.path.exists(bed_file):
            raise FileNotFoundError(f"BED file not found: {bed_file}")
        print(f"Using existing BED file: {bed_file}")
        step_prefix = "Step 1/1"

    # Set output file extension based on compression setting
    fq_ext = ".fq.gz" if compress_output else ".fq"
    remap_fq1 = f"{out_dir}/{bam_prefix}_remap_r1{fq_ext}"
    remap_fq2 = f"{out_dir}/{bam_prefix}_remap_r2{fq_ext}"

    # Fail closed if BAM and variant BED share zero contigs
    validate_bam_contigs_against_bed(
        bam_file,
        bed_file,
        right_label=f"variants ({Path(variant_file or bed_file).name})",
    )

    # Run unified single-pass BAM processing
    compress_str = "compressed" if compress_output else "uncompressed"
    indel_str = f", INDEL mode (max {max_indel_len}bp)" if include_indels else ""
    print(
        f"{step_prefix}: Running unified pipeline ({'parallel' if use_parallel else 'sequential'}, {compress_str}{indel_str})..."
    )

    # Check for BAM index for parallel mode
    bai_path = f"{bam_file}.bai"
    if use_parallel and not os.path.exists(bai_path):
        print(f"  Warning: BAM index not found ({bai_path}), falling back to sequential")
        use_parallel = False

    if use_parallel:
        stats = _unified_parallel(
            bam_file,
            bed_file,
            remap_fq1,
            remap_fq2,
            max_seqs=max_seqs,
            threads=threads,
            compression_threads=compression_threads,
            compress_output=compress_output,
            indel_mode=include_indels,
            max_indel_size=max_indel_len,
        )
    else:
        stats = _unified_sequential(
            bam_file,
            bed_file,
            remap_fq1,
            remap_fq2,
            max_seqs=max_seqs,
            threads=threads,
            compression_threads=compression_threads,
            compress_output=compress_output,
            indel_mode=include_indels,
            max_indel_size=max_indel_len,
        )

    print("\nUnified pipeline complete:")
    print(f"  Pairs processed: {stats['pairs_processed']:,}")
    print(f"  Pairs with variants: {stats['pairs_with_variants']:,}")
    print(f"  Pairs kept (no variants): {stats['pairs_kept']:,}")
    print(f"  Haplotypes written: {stats['haplotypes_written']:,}")
    print(f"  Output: {remap_fq1}")
    print(f"          {remap_fq2}")

    # Add output paths to stats
    stats["remap_fq1"] = remap_fq1
    stats["remap_fq2"] = remap_fq2
    stats["bed_file"] = bed_file
    stats["bam_file"] = bam_file

    result: dict[str, Any] = stats
    return result


# Decorator and Parser for read generation step
def tempdir_decorator(func: Callable[..., Any]) -> Callable[..., Any]:
    """Checks and makes tempdir for
    run_make_remap_reads()
    """

    @functools.wraps(func)
    def tempdir_wrapper(*args: Any, **kwargs: Any) -> Any:
        if kwargs.get("temp_loc") is not None:
            return func(*args, **kwargs)
        else:
            with tempfile.TemporaryDirectory() as tmpdir:
                kwargs["temp_loc"] = tmpdir
                return func(*args, **kwargs)

    return tempdir_wrapper


def _prepare_phased_pgen_snvs(bed: str, samples: list[str]) -> None:
    """Validate selected calls and encode homozygotes for the phased BED reader."""
    path = Path(bed)
    # The Rust multi-sample mapper expects paired alleles separated by a pipe.
    # A complete homozygote is independent of phase. Never infer phase for a het.
    with tempfile.TemporaryDirectory(dir=path.parent) as folder:
        validated = Path(folder) / "phased.bed"
        with path.open(encoding="utf-8") as stream, validated.open("w", encoding="utf-8") as dest:
            for row in stream:
                fields = row.rstrip("\n").split("\t")
                observed = set()
                for i, (sample, gt) in enumerate(zip(samples, fields[5:], strict=True), start=5):
                    alleles = gt.replace("/", "|").split("|")
                    if "." in alleles:
                        fields[i] = ".|."
                        continue
                    if len(alleles) != 2 or ("/" in gt and alleles[0] != alleles[1]):
                        raise ValueError(
                            f"Multi-sample SNV mapping requires phased diploid heterozygotes. "
                            f"Found {gt} at {fields[0]}:{int(fields[1]) + 1} for sample {sample}."
                        )
                    observed.update(alleles)
                    fields[i] = "|".join(alleles)
                # Missing donors do not provide evidence for a reference allele.
                if len(observed) < 2:
                    continue
                dest.write("\t".join(fields) + "\n")
        validated.replace(path)


@tempdir_decorator
def run_make_remap_reads(
    bam_file: str,
    variant_file: str,
    is_paired: bool | None = None,
    samples: str | list[str] | None = None,
    is_phased: bool | None = None,
    out_dir: str | None = None,
    temp_loc: str | None = None,
    out_json: str | None = None,
    include_indels: bool = False,
    max_indel_len: int = 10,
    biallelic_only: bool = True,
    insert_qual: int = 30,
    max_seqs: int = 64,
    threads: int = 1,
) -> None:
    """
    Parser that parses initial input.
    Finds intersecting variants and generates
    swapped allele reads to be remapped.


    :param bam_file: Path to BAM file
    :type bam_file: str
    :param variant_file: Path to variant file (VCF, VCF.GZ, BCF, or PGEN)
    :type variant_file: str
    :param is_paired: Whether reads are paired, defaults to None (auto-detect)
    :type is_paired: bool, optional
    :param samples: Sample(s) to use from variant file, defaults to None
    :type samples: str or List[str], optional
    :param is_phased: Whether variant file is phased, defaults to None (auto-detect)
    :type is_phased: bool, optional
    :param out_dir: Output directory, defaults to None
    :type out_dir: str, optional
    :param temp_loc: Temp directory for intermediary files, defaults to None
    :type temp_loc: str, optional
    :param out_json: Output JSON file path, defaults to None
    :type out_json: str, optional
    :param include_indels: Include indels in addition to SNPs, defaults to False
    :type include_indels: bool, optional
    :param max_indel_len: Maximum indel length (bp) to include, defaults to 10
    :type max_indel_len: int, optional
    :param insert_qual: Quality score for inserted bases (Phred), defaults to 30
    :type insert_qual: int, optional
    :param max_seqs: Maximum number of alternate sequences per read, defaults to 64
    :type max_seqs: int, optional
    :param threads: Number of threads for BAM I/O, defaults to 1
    :type threads: int, optional
    """
    # Create Data Files
    wasp_files = WaspDataFiles(
        bam_file,
        variant_file,
        is_paired=is_paired,
        samples=samples,
        is_phased=is_phased,
        out_dir=out_dir,
        temp_loc=temp_loc,
        single_sample_snv=not include_indels,
    )

    # Create Checks for not integrated options
    if include_indels and not wasp_files.is_phased:
        raise ValueError("Unphased indel mapping is unsupported")
    if wasp_files.samples and len(wasp_files.samples) > 1 and wasp_files.is_phased is False:
        raise ValueError("Unphased multi-sample mapping is unsupported")

    if wasp_files.samples is None:
        raise ValueError("SNV mapping requires --samples to select at least one donor")

    _require_samtools()

    assert isinstance(wasp_files.samples, list), "samples should be normalized to list"
    if wasp_files.is_paired:
        assert wasp_files.remap_fq2 is not None, "remap_fq2 should be set when is_paired is True"

    Path(str(wasp_files.out_dir)).mkdir(parents=True, exist_ok=True)

    # Create Intermediary Files
    telemetry: dict[str, int] = {}
    if len(wasp_files.samples) == 1 and not include_indels:
        telemetry.update(
            single_sample_snv_to_bed(
                str(wasp_files.variant_file),
                wasp_files.vcf_bed,
                wasp_files.samples[0],
                is_phased,
                biallelic_only,
            )
        )
        wasp_files.is_phased = is_phased is not False and telemetry["unphased_hets"] == 0
        wasp_files.phase_policy = {None: "auto", True: "phased", False: "unphased"}[is_phased]
    elif not include_indels:
        from wasp2_rust import multi_sample_snv_bed

        if Path(wasp_files.variant_file).suffix.lower() == ".pgen":
            vcf_to_bed(
                vcf_file=str(wasp_files.variant_file),
                out_bed=wasp_files.vcf_bed,
                samples=wasp_files.samples,
                biallelic_only=biallelic_only,
            )
            _prepare_phased_pgen_snvs(wasp_files.vcf_bed, wasp_files.samples)
        else:
            multi_sample_snv_bed(
                str(wasp_files.variant_file), wasp_files.vcf_bed, wasp_files.samples, biallelic_only
            )
        wasp_files.is_phased = True
        wasp_files.phase_policy = "phased" if is_phased else "auto"
    else:
        vcf_to_bed(
            vcf_file=str(wasp_files.variant_file),
            out_bed=wasp_files.vcf_bed,
            samples=wasp_files.samples,
            include_indels=include_indels,
            max_indel_len=max_indel_len,
            biallelic_only=biallelic_only,
        )

    validate_bam_contigs_against_bed(
        str(wasp_files.bam_file),
        wasp_files.vcf_bed,
        right_label=f"variants ({Path(wasp_files.variant_file).name})",
    )

    process_bam(
        bam_file=str(wasp_files.bam_file),
        vcf_bed=wasp_files.vcf_bed,
        remap_bam=wasp_files.to_remap_bam,
        remap_reads=wasp_files.remap_reads,
        keep_bam=wasp_files.keep_bam,
        is_paired=wasp_files.is_paired,
        threads=threads,
    )

    intersect_reads(
        remap_bam=wasp_files.to_remap_bam,
        vcf_bed=wasp_files.vcf_bed,
        out_bed=wasp_files.intersect_file,
        num_samples=len(wasp_files.samples),
    )

    # Create remap fq
    write_remap_bam(
        wasp_files.to_remap_bam,
        wasp_files.intersect_file,
        wasp_files.remap_fq1,
        wasp_files.remap_fq2,
        wasp_files.samples,
        include_indels=include_indels,
        insert_qual=insert_qual,
        max_seqs=max_seqs,
        telemetry=telemetry,
        is_paired=bool(wasp_files.is_paired),
    )

    wasp_files.phase_telemetry = telemetry

    # Record split Figure 1E non-overlap vs. overlap candidate telemetry in wasp_data_files.json
    _populate_make_reads_split_telemetry(wasp_files)

    wasp_files.write_data(out_file=out_json)  # export json


def _count_primary_templates_and_reads(bam_path: str) -> tuple[int, int]:
    """Count `(unique_primary_qnames, primary_mapped_reads)` in a BAM file."""
    import pysam

    qnames: set[str] = set()
    n_reads = 0
    if not os.path.exists(bam_path):
        return 0, 0
    with pysam.AlignmentFile(bam_path, "rb") as bf:
        for rec in bf.fetch(until_eof=True):
            if rec.is_unmapped or rec.is_secondary or rec.is_supplementary:
                continue
            n_reads += 1
            if rec.query_name is not None:
                qnames.add(rec.query_name)
    return len(qnames), n_reads


def _count_fastq_parent_templates(fq_path: str | None) -> tuple[int, int]:
    """Count `(unique_parent_qnames, emitted_fastq_records)` from a WASP swapped-allele FASTQ."""
    if not fq_path or not os.path.exists(fq_path):
        return 0, 0
    parents: set[str] = set()
    n_recs = 0
    with open(fq_path, encoding="utf-8") as fh:
        while True:
            hdr = fh.readline()
            if not hdr:
                break
            _seq = fh.readline()
            _plus = fh.readline()
            _qual = fh.readline()
            n_recs += 1
            token = hdr.strip().lstrip("@").split()[0]
            if token.endswith("/1") or token.endswith("/2"):
                token = token[:-2]
            parents.add(token.split("_WASP_")[0])
    return len(parents), n_recs


def _populate_make_reads_split_telemetry(wasp_files: WaspDataFiles) -> None:
    kept_templates, kept_reads = _count_primary_templates_and_reads(wasp_files.keep_bam)
    cand_templates, cand_reads = _count_primary_templates_and_reads(wasp_files.to_remap_bam)
    emitted_parents, emitted_r1_recs = _count_fastq_parent_templates(wasp_files.remap_fq1)
    wasp_files.nonoverlap_kept_pairs = kept_templates
    wasp_files.nonoverlap_kept_reads = kept_reads
    if not emitted_r1_recs and Path(wasp_files.vcf_bed).stat().st_size:
        warning(
            f"No swapped reads were written. {cand_templates} templates overlap selected "
            "variants. Check coverage, genotype phase and --max-seqs."
        )
    wasp_files.overlap_candidate_pairs = cand_templates
    wasp_files.overlap_candidate_reads = cand_reads
    wasp_files.remap_emitted_parent_pairs = emitted_parents
    wasp_files.remap_emitted_fastq_records = (
        emitted_r1_recs * 2 if wasp_files.is_paired else emitted_r1_recs
    )


# Decorator and Parser for post remap filtering
def check_filt_input(func: Callable[..., Any]) -> Callable[..., Any]:
    """Decorator that parses valid input types
    for run_wasp_filt()

    :param func: _description_
    :type func: _type_
    :raises ValueError: _description_
    :return: _description_
    :rtype: _type_
    """

    @functools.wraps(func)
    def filt_wrapper(*args: Any, **kwargs: Any) -> Any:
        if not kwargs.get("use_rust", True):
            raise ValueError(
                "use_rust=False (--no-rust) is no longer supported; remapping filtering always requires Rust."
            )
        # Check if to_remap and keep bam given
        bam_input = all((kwargs.get("to_remap_bam"), kwargs.get("keep_bam")))

        # If json used instead of bams
        if kwargs.get("wasp_data_json") is not None:
            json_path = kwargs.pop("wasp_data_json")
            with open(json_path) as json_file:
                json_dict = json.load(json_file)
            kwargs["_wasp_data_json_path"] = json_path

            if bam_input or any((kwargs.get("to_remap_bam"), kwargs.get("keep_bam"))):
                # Raise warning if json and bams given
                warnings.warn(
                    "Provided to_remap_bam+keep_bam ignored, using json input\n"
                    "Recommended Input of EITHER:\n"
                    "1. wasp_data_json\n2. to_remap_bam AND keep_bam",
                    stacklevel=2,
                )

            # Set json inputs to bams
            kwargs["to_remap_bam"] = json_dict["to_remap_bam"]
            kwargs["keep_bam"] = json_dict["keep_bam"]
            if "is_paired" in json_dict and kwargs.get("is_paired") is None:
                kwargs["is_paired"] = json_dict["is_paired"]

        elif not bam_input:
            raise ValueError("Must provide either wasp_data_json OR BOTH to_remap_bam + keep_bam")

        elif "wasp_data_json" in kwargs:
            # remove if None, but key exists in kwargs
            kwargs.pop("wasp_data_json")

        # Create default name if wasp_out_bam not given
        if kwargs.get("wasp_out_bam") is None:
            # If data included in json
            try:
                out_dir = json_dict["out_dir"]
                bam_prefix = json_dict["bam_prefix"]
            except (KeyError, NameError):
                out_dir = Path(kwargs["keep_bam"]).parent
                bam_prefix = Path(kwargs["keep_bam"]).name.rsplit("_keep.bam")[0]

            # create output file
            kwargs["wasp_out_bam"] = f"{out_dir}/{bam_prefix}_wasp_filt.bam"

        return func(*args, **kwargs)

    return filt_wrapper


@check_filt_input
def run_wasp_filt(
    remapped_bam: str,
    to_remap_bam: str,
    keep_bam: str,
    wasp_out_bam: str,
    remap_keep_bam: str | None = None,
    remap_keep_file: str | None = None,
    threads: int = 1,
    use_rust: bool = True,
    same_locus_slop: int = 0,
    is_paired: bool | None = None,
    _wasp_data_json_path: str | None = None,
) -> None:
    """
    Filter reads that remap to the same loc
    and merges with non-remapped reads to create
    a complete WASP filtered BAM

    :param remapped_bam: _description_
    :type remapped_bam: _type_
    :param to_remap_bam: _description_
    :type to_remap_bam: _type_
    :param keep_bam: _description_
    :type keep_bam: _type_
    :param wasp_out_bam: _description_
    :type wasp_out_bam: _type_
    :param remap_keep_bam: _description_, defaults to None
    :type remap_keep_bam: _type_, optional
    :param remap_keep_file: _description_, defaults to None
    :type remap_keep_file: _type_, optional
    :param threads: Number of threads for BAM I/O, defaults to 1
    :type threads: int, optional
    :param use_rust: Deprecated; Rust is now always used. Kept for backward compatibility.
    :type use_rust: bool, optional
    :param same_locus_slop: Tolerance (bp) for same locus test, defaults to 0
    :type same_locus_slop: int, optional
    """
    if not use_rust:
        raise ValueError(
            "use_rust=False (--no-rust) is no longer supported; remapping filtering always requires Rust."
        )
    _require_samtools()
    # Handle temp
    if remap_keep_bam is None:
        with tempfile.TemporaryDirectory() as tmpdir:
            remap_keep_bam = f"{tmpdir}/wasp_remap_filt.bam"

            filt_remapped_reads(
                to_remap_bam,
                remapped_bam,
                remap_keep_bam,
                keep_read_file=remap_keep_file,
                threads=threads,
                same_locus_slop=same_locus_slop,
                is_paired=is_paired,
            )
            _record_post_filter_split_telemetry(
                keep_bam=keep_bam,
                to_remap_bam=to_remap_bam,
                remap_keep_bam=remap_keep_bam,
                wasp_data_json_path=_wasp_data_json_path,
            )

            merge_filt_bam(keep_bam, remap_keep_bam, wasp_out_bam, threads=threads)
    else:
        filt_remapped_reads(
            to_remap_bam,
            remapped_bam,
            remap_keep_bam,
            keep_read_file=remap_keep_file,
            threads=threads,
            same_locus_slop=same_locus_slop,
            is_paired=is_paired,
        )
        _record_post_filter_split_telemetry(
            keep_bam=keep_bam,
            to_remap_bam=to_remap_bam,
            remap_keep_bam=remap_keep_bam,
            wasp_data_json_path=_wasp_data_json_path,
        )

        print(f"\nWrote remapped bam with filtered reads to...\n{remap_keep_bam}\n")

        merge_filt_bam(keep_bam, remap_keep_bam, wasp_out_bam, threads=threads)

    # Finished
    print(f"\nWASP filtered Bam written to...\n{wasp_out_bam}\n")


def _record_post_filter_split_telemetry(
    keep_bam: str,
    to_remap_bam: str,
    remap_keep_bam: str,
    wasp_data_json_path: str | None,
) -> None:
    if not wasp_data_json_path or not os.path.exists(wasp_data_json_path):
        return
    kept_templates, _ = _count_primary_templates_and_reads(keep_bam)
    cand_templates, _ = _count_primary_templates_and_reads(to_remap_bam)
    ret_templates, ret_reads = _count_primary_templates_and_reads(remap_keep_bam)
    with open(wasp_data_json_path, encoding="utf-8") as fh:
        payload = json.load(fh)
    payload["nonoverlap_kept_pairs"] = kept_templates
    payload["overlap_candidate_pairs"] = cand_templates
    payload["overlap_retained_pairs"] = ret_templates
    payload["overlap_retained_reads"] = ret_reads
    payload["overlap_rejected_pairs"] = max(0, cand_templates - ret_templates)
    payload["total_retained_pairs"] = kept_templates + ret_templates
    with open(wasp_data_json_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh)
