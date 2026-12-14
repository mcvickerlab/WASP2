"""Generate allele-swapped reads for remapping.

Provides functions for creating FASTQ files with haplotype-swapped reads
that need to be remapped to check for mapping bias.
"""

from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

import pysam

from wasp2.cli import (
    create_progress,
    detail,
    error,
    print_file_path,
    rust_status,
    status,
    success,
)

# Rust acceleration (required; no fallback)
from wasp2_rust import (
    remap_all_chromosomes,
    remap_all_chromosomes_single,
    remap_chromosome,
    remap_chromosome_multi,
    remap_chromosome_multi_single,
)


def _write_remap_bam_rust_optimized(
    bam_file: str,
    intersect_file: str,
    r1_out: str,
    r2_out: str,
    max_seqs: int = 64,
    parallel: bool = True,
    insert_qual: int = 30,
    telemetry: dict[str, int] | None = None,
) -> None:
    """
    Optimized Rust remapping - parses intersect file ONCE, processes chromosomes in parallel.

    This is the fastest implementation:
    - Parses intersect file once (22x fewer parse operations for RNA-seq)
    - Uses rayon for parallel chromosome processing (4-8x speedup with 8 cores)
    - Total expected speedup: ~100x for large RNA-seq datasets
    """
    mode = "parallel" if parallel else "sequential"
    rust_status(f"Using optimized Rust remapper (parse-once, {mode})")
    pairs, haps = remap_all_chromosomes(
        bam_file,
        intersect_file,
        r1_out,
        r2_out,
        max_seqs=max_seqs,
        parallel=parallel,
        insert_qual=insert_qual,
        **({"telemetry": telemetry} if telemetry is not None else {}),
    )

    success(f"Rust remapper (optimized): {pairs:,} pairs → {haps:,} haplotypes")
    print_file_path("R1 output", r1_out)
    print_file_path("R2 output", r2_out)


def _write_remap_bam_rust(
    bam_file: str, intersect_file: str, r1_out: str, r2_out: str, max_seqs: int = 64
) -> None:
    """Rust-accelerated remapping implementation (5-7x faster than Python) - LEGACY per-chromosome version"""
    # Get chromosomes that have variants in the intersect file
    # This avoids processing ~170 empty chromosomes (major speedup!)
    intersect_chroms = set()
    with open(intersect_file) as f:
        for line in f:
            chrom = line.split("\t")[0]
            intersect_chroms.add(chrom)

    # Filter BAM chromosomes to only those with variants
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        chromosomes = [c for c in bam.header.references if c in intersect_chroms]

    status(f"Processing {len(chromosomes)} chromosomes with variants")

    # Create temp directory for per-chromosome outputs
    with tempfile.TemporaryDirectory() as tmpdir:
        total_pairs = 0
        total_haps = 0

        with create_progress() as progress:
            task = progress.add_task("Remapping chromosomes", total=len(chromosomes))

            # Process each chromosome with Rust
            for chrom in chromosomes:
                chrom_r1 = f"{tmpdir}/{chrom}_r1.fq"
                chrom_r2 = f"{tmpdir}/{chrom}_r2.fq"

                try:
                    pairs, haps = remap_chromosome(
                        bam_file, intersect_file, chrom, chrom_r1, chrom_r2, max_seqs=max_seqs
                    )
                    total_pairs += pairs
                    total_haps += haps
                    if pairs > 0:
                        detail(f"{chrom}: {pairs:,} pairs → {haps:,} haplotypes")
                except (RuntimeError, OSError) as e:
                    error(f"{chrom}: Error - {e}")

                progress.update(task, advance=1)

        # Concatenate all R1 files
        r1_files = sorted(Path(tmpdir).glob("*_r1.fq"))
        with open(r1_out, "wb") as outfile:
            for fq_path in r1_files:
                with open(fq_path, "rb") as infile:
                    shutil.copyfileobj(infile, outfile)

        # Concatenate all R2 files
        r2_files = sorted(Path(tmpdir).glob("*_r2.fq"))
        with open(r2_out, "wb") as outfile:
            for fq_path in r2_files:
                with open(fq_path, "rb") as infile:
                    shutil.copyfileobj(infile, outfile)

        success(f"Rust remapper: {total_pairs:,} pairs → {total_haps:,} haplotypes")
        print_file_path("R1 output", r1_out)
        print_file_path("R2 output", r2_out)


def _write_remap_bam_rust_multi(
    bam_file: str,
    intersect_file: str,
    r1_out: str,
    r2_out: str,
    num_samples: int,
    max_seqs: int = 64,
) -> None:
    """Rust-accelerated multi-sample remapping implementation"""
    # Get chromosomes that have variants in the intersect file
    intersect_chroms = set()
    with open(intersect_file) as f:
        for line in f:
            chrom = line.split("\t")[0]
            intersect_chroms.add(chrom)

    # Filter BAM chromosomes to only those with variants
    with pysam.AlignmentFile(bam_file, "rb") as bam:
        chromosomes = [c for c in bam.header.references if c in intersect_chroms]

    status(f"Processing {len(chromosomes)} chromosomes with variants ({num_samples} samples)")

    # Create temp directory for per-chromosome outputs
    with tempfile.TemporaryDirectory() as tmpdir:
        total_pairs = 0
        total_haps = 0

        with create_progress() as progress:
            task = progress.add_task("Multi-sample remapping", total=len(chromosomes))

            # Process each chromosome with Rust multi-sample
            for chrom in chromosomes:
                chrom_r1 = f"{tmpdir}/{chrom}_r1.fq"
                chrom_r2 = f"{tmpdir}/{chrom}_r2.fq"

                try:
                    pairs, haps = remap_chromosome_multi(
                        bam_file,
                        intersect_file,
                        chrom,
                        chrom_r1,
                        chrom_r2,
                        num_samples=num_samples,
                        max_seqs=max_seqs,
                    )
                    total_pairs += pairs
                    total_haps += haps
                    if pairs > 0:
                        detail(f"{chrom}: {pairs:,} pairs → {haps:,} haplotypes")
                except (RuntimeError, OSError) as e:
                    error(f"{chrom}: Error - {e}")

                progress.update(task, advance=1)

        # Concatenate all R1 files
        r1_files = sorted(Path(tmpdir).glob("*_r1.fq"))
        with open(r1_out, "wb") as outfile:
            for fq_path in r1_files:
                with open(fq_path, "rb") as infile:
                    shutil.copyfileobj(infile, outfile)

        # Concatenate all R2 files
        r2_files = sorted(Path(tmpdir).glob("*_r2.fq"))
        with open(r2_out, "wb") as outfile:
            for fq_path in r2_files:
                with open(fq_path, "rb") as infile:
                    shutil.copyfileobj(infile, outfile)

        success(f"Rust multi-sample remapper: {total_pairs:,} pairs → {total_haps:,} haplotypes")
        print_file_path("R1 output", r1_out)
        print_file_path("R2 output", r2_out)


def _write_remap_bam_rust_single(
    bam_file: str,
    intersect_file: str,
    fq_out: str,
    max_seqs: int = 64,
    parallel: bool = True,
    insert_qual: int = 30,
    telemetry: dict[str, int] | None = None,
) -> None:
    mode = "parallel" if parallel else "sequential"
    rust_status(f"Using optimized single-end Rust remapper (parse-once, {mode})")
    reads, haps = remap_all_chromosomes_single(
        bam_file,
        intersect_file,
        fq_out,
        max_seqs=max_seqs,
        parallel=parallel,
        insert_qual=insert_qual,
        **({"telemetry": telemetry} if telemetry is not None else {}),
    )
    success(f"Rust single-end remapper: {reads:,} reads → {haps:,} haplotypes")
    print_file_path("FASTQ output", fq_out)


def _write_remap_bam_rust_multi_single(
    bam_file: str,
    intersect_file: str,
    fq_out: str,
    num_samples: int,
    max_seqs: int = 64,
) -> None:
    intersect_chroms = set()
    with open(intersect_file) as f:
        for line in f:
            if line.strip():
                intersect_chroms.add(line.split("\t")[0])

    with pysam.AlignmentFile(bam_file, "rb") as bam:
        chromosomes = [c for c in bam.header.references if c in intersect_chroms]

    status(
        f"Processing {len(chromosomes)} single-end chromosomes with variants ({num_samples} samples)"
    )
    with tempfile.TemporaryDirectory() as tmpdir:
        total_reads = 0
        total_haps = 0
        for chrom in chromosomes:
            chrom_fq = f"{tmpdir}/{chrom}.fq"
            reads, haps = remap_chromosome_multi_single(
                bam_file,
                intersect_file,
                chrom,
                chrom_fq,
                num_samples=num_samples,
                max_seqs=max_seqs,
            )
            total_reads += reads
            total_haps += haps
        fq_files = sorted(Path(tmpdir).glob("*.fq"))
        with open(fq_out, "wb") as outfile:
            for fq_path in fq_files:
                with open(fq_path, "rb") as infile:
                    shutil.copyfileobj(infile, outfile)
        success(
            f"Rust multi-sample single-end remapper: {total_reads:,} reads → {total_haps:,} haplotypes"
        )
        print_file_path("FASTQ output", fq_out)


def write_remap_bam(
    bam_file: str,
    intersect_file: str,
    r1_out: str,
    r2_out: str | None,
    samples: list[str],
    max_seqs: int = 64,
    include_indels: bool = False,
    insert_qual: int = 30,
    is_paired: bool = True,
    telemetry: dict[str, int] | None = None,
) -> None:
    """Rust-accelerated remapping - parses intersect file once, processes chromosomes in parallel.

    Uses Rust acceleration (required; no fallback).
    """
    num_samples = len(samples)

    if not is_paired:
        if num_samples == 1:
            _write_remap_bam_rust_single(
                bam_file,
                intersect_file,
                r1_out,
                max_seqs=max_seqs,
                parallel=True,
                insert_qual=insert_qual,
                telemetry=telemetry,
            )
        else:
            if include_indels:
                raise ValueError("Multi-sample remapping supports SNPs only; omit --indels")
            _write_remap_bam_rust_multi_single(
                bam_file, intersect_file, r1_out, num_samples=num_samples, max_seqs=max_seqs
            )
        return

    assert r2_out is not None, "r2_out must be provided when is_paired is True"
    if num_samples == 1:
        # Single sample: use optimized all-chromosome Rust
        _write_remap_bam_rust_optimized(
            bam_file,
            intersect_file,
            r1_out,
            r2_out,
            max_seqs,
            parallel=True,
            insert_qual=insert_qual,
            telemetry=telemetry,
        )
    else:
        if include_indels:
            raise ValueError("Multi-sample remapping supports SNPs only; omit --indels")
        # Multi-sample: use per-chromosome Rust
        _write_remap_bam_rust_multi(bam_file, intersect_file, r1_out, r2_out, num_samples, max_seqs)
