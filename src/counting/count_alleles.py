"""Allele counting functions using Rust-accelerated BAM processing."""

from __future__ import annotations

import os
import timeit
from collections.abc import Iterator
from pathlib import Path
from typing import TYPE_CHECKING

import polars as pl

from wasp2.cli import create_progress, detail, rust_status, success
from wasp2.contigs import validate_bam_contigs_against_names

if TYPE_CHECKING:
    import pysam

# Try to import Rust acceleration (required; no Python fallback)
try:
    from wasp2_rust import BamCounter as RustBamCounter

    RUST_AVAILABLE = True
except ImportError:
    RUST_AVAILABLE = False


def count_snp_alleles_rust(
    bam_file: str,
    chrom: str,
    snp_list: Iterator[tuple[int, str, str]],
    threads: int | None = None,
) -> list[tuple[str, int, int, int, int]]:
    """
    Rust-accelerated version of count_snp_alleles

    :param str bam_file: Path to BAM file
    :param str chrom: Chromosome name
    :param snp_list: Iterator of (pos, ref, alt) tuples
    :param int threads: Optional number of threads (default 1 or WASP2_RUST_THREADS env)
    :return list: List of (chrom, pos, ref_count, alt_count, other_count) tuples
    """
    rust_threads_env = os.environ.get("WASP2_RUST_THREADS") if threads is None else None
    try:
        rust_threads = (
            threads if threads is not None else (int(rust_threads_env) if rust_threads_env else 1)
        )
    except ValueError:
        rust_threads = 1
    rust_threads = max(1, rust_threads)

    # Convert snp_list to list of regions for Rust
    regions = [(chrom, pos, ref, alt) for pos, ref, alt in snp_list]

    # Create Rust BAM counter
    counter = RustBamCounter(bam_file)

    # Count alleles (returns list of (ref_count, alt_count, other_count))
    # min_qual=0 matches WASP2 behavior (no quality filtering)
    counts = counter.count_alleles(regions, min_qual=0, threads=rust_threads)

    # Combine with chromosome and position info
    allele_counts = [
        (chrom, pos, ref_count, alt_count, other_count)
        for (_, pos, _, _), (ref_count, alt_count, other_count) in zip(regions, counts)
    ]

    return allele_counts


def make_count_df(bam_file: str, df: pl.DataFrame, use_rust: bool = True) -> pl.DataFrame:
    """Make DataFrame containing all intersections and allele counts.

    Parameters
    ----------
    bam_file : str
        Path to BAM file.
    df : pl.DataFrame
        DataFrame of intersections, output from parse_(intersect/gene)_df().
    use_rust : bool, optional
        Use Rust acceleration if available, by default True.

    Returns
    -------
    pl.DataFrame
        DataFrame of counts joined with input intersections.

    Raises
    ------
    RuntimeError
        If Rust BAM counter is not available.
    """
    count_list = []

    unique_snps = df.select(["chrom", "pos", "ref", "alt"]).unique(maintain_order=True)

    if unique_snps.select(["chrom", "pos"]).is_duplicated().any():
        raise ValueError(
            "Bulk allele counting supports biallelic positions only; "
            "remove multi-allelic sites before counting"
        )

    # Require Rust path (no Python fallback)
    if not use_rust:
        raise ValueError(
            "use_rust=False (--no-rust) is no longer supported; the native Rust counter is required."
        )
    if not RUST_AVAILABLE:
        raise RuntimeError(
            "Rust BAM counter not available. Build the extension with "
            "`maturin develop --release` in the WASP2 env."
        )

    rust_threads_env = os.environ.get("WASP2_RUST_THREADS")
    try:
        rust_threads = int(rust_threads_env) if rust_threads_env else 1
    except ValueError:
        rust_threads = 1
    rust_threads = max(1, rust_threads)
    rust_status(f"Using Rust acceleration for BAM counting (threads={rust_threads})")

    total_start = timeit.default_timer()
    chrom_partitions = unique_snps.partition_by("chrom", maintain_order=True, as_dict=True)
    if chrom_partitions and Path(bam_file).is_file():
        validate_bam_contigs_against_names(
            bam_file,
            (chrom for (chrom,) in chrom_partitions),
            right_label="variants",
        )
    chrom_row_counts = dict(df.group_by("chrom").len().iter_rows())
    total_chroms = len(chrom_partitions)

    with create_progress() as progress:
        task = progress.add_task("Counting alleles", total=total_chroms)

        for (chrom,), chrom_snps in chrom_partitions.items():
            snp_list = chrom_snps.select(["pos", "ref", "alt"]).iter_rows()

            start = timeit.default_timer()

            count_list.extend(
                count_snp_alleles_rust(bam_file, chrom, snp_list, threads=rust_threads)
            )
            elapsed = timeit.default_timer() - start
            detail(f"{chrom}: Counted {chrom_row_counts.get(chrom, 0)} SNPs in {elapsed:.2f}s")

            progress.update(task, advance=1)

    total_end = timeit.default_timer()
    success(f"Counted all SNPs in {total_end - total_start:.2f} seconds")

    # Previously used str as chrom instead of cat
    chrom_enum = pl.Enum(df.get_column("chrom").cat.get_categories())

    if count_list:
        c_chrom, c_pos, c_ref, c_alt, c_other = zip(*count_list)
        count_df = pl.DataFrame(
            {
                "chrom": pl.Series("chrom", c_chrom, dtype=chrom_enum),
                "pos": pl.Series("pos", c_pos, dtype=pl.UInt32),
                "ref_count": pl.Series("ref_count", c_ref, dtype=pl.UInt32),
                "alt_count": pl.Series("alt_count", c_alt, dtype=pl.UInt32),
                "other_count": pl.Series("other_count", c_other, dtype=pl.UInt32),
            }
        )
    else:
        count_df = pl.DataFrame(
            schema={
                "chrom": chrom_enum,
                "pos": pl.UInt32,
                "ref_count": pl.UInt32,
                "alt_count": pl.UInt32,
                "other_count": pl.UInt32,
            }
        )

    # Older supported Polars releases require identical join-key dtypes.
    # Preserve the caller's position dtype rather than relying on coercion.
    count_df = count_df.with_columns(pl.col("pos").cast(df.schema["pos"]))
    df = df.with_columns([pl.col("chrom").cast(chrom_enum)]).join(
        count_df, on=["chrom", "pos"], how="left"
    )

    return df


# Legacy helper retained for imports in counting/count_alleles_sc.py
def find_read_aln_pos(read: pysam.AlignedSegment, pos: int) -> int | None:
    """Find query position for a given reference position using binary search.

    Parameters
    ----------
    read : pysam.AlignedSegment
        Aligned read from BAM file.
    pos : int
        Reference position (0-based).

    Returns
    -------
    int | None
        Query position if found, None otherwise.
    """
    aln_list = read.get_aligned_pairs(True)
    # bisect_left using manual loop to avoid Python <3.10 key support
    lo, hi = 0, len(aln_list)
    while lo < hi:
        mid = (lo + hi) // 2
        if aln_list[mid][1] < pos:
            lo = mid + 1
        else:
            hi = mid
    if lo != len(aln_list) and aln_list[lo][1] == pos:
        return aln_list[lo][0]
    return None
