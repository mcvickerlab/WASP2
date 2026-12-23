"""Single-cell allele counting functions."""

from __future__ import annotations

import logging
import os
import timeit
from collections import defaultdict
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
from pysam.libcalignmentfile import AlignmentFile
from scipy.sparse import csr_matrix

from wasp2.contigs import validate_bam_contigs_against_names

# Local imports
from .count_alleles import find_read_aln_pos

logger = logging.getLogger(__name__)

# The normal counting path requires Rust; Python is an explicit reference path.
try:
    from wasp2_rust import BamCounterSC as _RustSC

    RUST_SC_AVAILABLE = True
except ImportError:
    RUST_SC_AVAILABLE = False


def _sparse_from_counts(
    counts: defaultdict[tuple[int, int], int],
    shape: tuple[int, int],
) -> csr_matrix:
    if not counts:
        return csr_matrix(shape, dtype=np.uint64)
    n = len(counts)
    keys = counts.keys()
    rows = np.fromiter((k[0] for k in keys), dtype=np.int32, count=n)
    cols = np.fromiter((k[1] for k in keys), dtype=np.int32, count=n)
    data = np.fromiter(counts.values(), dtype=np.uint64, count=n)
    return csr_matrix((data, (rows, cols)), shape=shape, dtype=np.uint64)


class CountStatsSC:
    """Container for mutable single-cell counting statistics.

    Tracks allele counts and metadata per chromosome during counting.
    """

    def __init__(self) -> None:
        self.ref_count: defaultdict[tuple[int, int], int] = defaultdict(int)
        self.alt_count: defaultdict[tuple[int, int], int] = defaultdict(int)
        self.other_count: defaultdict[tuple[int, int], int] = defaultdict(int)

        # Keep track of metadata

        # Number
        self.num_snps: defaultdict[str, int] = defaultdict(int)
        self.num_barcodes: defaultdict[str, int] = defaultdict(int)
        self.reads_counted: defaultdict[str, int] = defaultdict(int)

        # Reads that were not counted
        self.reads_skipped_no_barcode: defaultdict[str, int] = defaultdict(int)
        self.reads_skipped_barcode_no_index: defaultdict[str, int] = defaultdict(int)
        self.reads_skipped_prev_counted: defaultdict[str, int] = defaultdict(int)
        self.reads_skipped_no_sequence: defaultdict[str, int] = defaultdict(int)
        self.reads_skipped_no_aln_pos: defaultdict[str, int] = defaultdict(int)
        self.reads_skipped_seq_error: defaultdict[str, int] = defaultdict(int)

    def stats_to_df(self) -> pd.DataFrame:
        """Convert statistics to a pandas DataFrame."""
        stat_attributes = [
            "num_snps",
            "num_barcodes",
            "reads_counted",
            "reads_skipped_no_barcode",
            "reads_skipped_barcode_no_index",
            "reads_skipped_prev_counted",
            "reads_skipped_no_sequence",
            "reads_skipped_no_aln_pos",
            "reads_skipped_seq_error",
        ]

        stat_df = pd.DataFrame({key: getattr(self, key) for key in stat_attributes}).reset_index(
            names="chrom"
        )

        return stat_df


def make_count_matrix(
    bam_file: str,
    df: pl.DataFrame,
    bc_dict: dict[str, int],
    include_samples: list[str] | None = None,
    include_features: list[str] | None = None,
    use_rust: bool = True,
) -> ad.AnnData:
    """Create sparse count matrix from BAM and variant data.

    Parameters
    ----------
    bam_file : str
        Path to BAM file with cell barcodes.
    df : pl.DataFrame
        DataFrame with variant positions from intersection.
    bc_dict : dict[str, int]
        Mapping of cell barcodes to integer indices.
    include_samples : list[str] | None, optional
        Sample columns to include from variant data, by default None.
    include_features : list[str] | None, optional
        Feature columns to include, by default None.
    use_rust : bool, optional
        Use the Rust per-cell counter, by default True. Raises ImportError when
        the native extension is unavailable. Set False explicitly to use the
        Python reference counter.

    Returns
    -------
    ad.AnnData
        AnnData object with count matrices in layers (ref, alt, other).
    """
    if use_rust and not RUST_SC_AVAILABLE:
        raise ImportError(
            "Single-cell counting requires the wasp2_rust native extension. "
            "Reinstall WASP2 using a compatible wheel or build the extension with "
            "`maturin develop --release` from the source checkout. "
            "The Python reference counter requires explicit use_rust=False."
        )

    chrom_list = df.get_column("chrom").unique(maintain_order=True)

    # Add genotypes annotations
    snp_df_cols = ["chrom", "pos", "ref", "alt"]
    if include_samples is not None:
        sample_cols = list(include_samples)
        missing_sample_cols = [col for col in sample_cols if col not in df.columns]
        if missing_sample_cols and len(sample_cols) == 1 and "GT" in df.columns:
            sample_name = sample_cols[0]
            df = df.with_columns(pl.col("GT").alias(sample_name))
        snp_df_cols.extend(sample_cols)

    snp_df = df.select(snp_df_cols).unique(maintain_order=True).with_row_index()

    if not snp_df.is_empty() and Path(bam_file).is_file():
        validate_bam_contigs_against_names(
            bam_file,
            chrom_list.to_list(),
            right_label="variants",
        )

    sc_counts = CountStatsSC()  # Class that holds total count data

    if use_rust:
        start = timeit.default_timer()
        count_bc_snp_alleles_rust(
            bam_file=bam_file,
            bc_dict=bc_dict,
            snp_df=snp_df,
            sc_counts=sc_counts,
        )
        logger.info(
            "Rust SC counter: %d SNPs across %d chromosomes in %.2f s",
            snp_df.shape[0],
            chrom_list.len(),
            timeit.default_timer() - start,
        )
    else:
        with AlignmentFile(bam_file, "rb") as bam:
            for chrom in chrom_list:
                chrom_df = snp_df.filter(pl.col("chrom") == chrom)

                start = timeit.default_timer()

                try:
                    count_bc_snp_alleles(
                        bam=bam,
                        bc_dict=bc_dict,
                        chrom=chrom,
                        snp_list=chrom_df.select(["index", "pos", "ref", "alt"]).iter_rows(),
                        sc_counts=sc_counts,
                    )
                except ValueError:
                    logger.warning("Skipping %s: Contig not found!", chrom)
                else:
                    logger.info(
                        "%s: Counted %d SNPs in %.2f seconds",
                        chrom,
                        chrom_df.height,
                        timeit.default_timer() - start,
                    )

    # Create sparse matrices
    matrix_shape = (snp_df.shape[0], len(bc_dict))
    sparse_ref = _sparse_from_counts(sc_counts.ref_count, matrix_shape)
    sparse_alt = _sparse_from_counts(sc_counts.alt_count, matrix_shape)
    sparse_other = _sparse_from_counts(sc_counts.other_count, matrix_shape)

    # Create anndata With total as X
    adata = ad.AnnData(
        X=sparse_ref + sparse_alt + sparse_other,
        layers={"ref": sparse_ref, "alt": sparse_alt, "other": sparse_other},
    )

    adata.obs = pd.DataFrame(snp_df.to_dict(as_series=False))
    adata.obs["ref_count"] = adata.layers["ref"].sum(axis=1).T.A1
    adata.obs["alt_count"] = adata.layers["alt"].sum(axis=1).T.A1

    # Add barcode names
    adata.var_names = bc_dict.keys()

    # Add genotypes to anndata
    if include_samples is not None:
        adata.uns["samples"] = include_samples

    feature_cols = include_features or []
    if not feature_cols and "region" in df.columns:
        feature_cols = ["region"]

    if feature_cols:
        feature_df = (
            df.join(snp_df, on=["chrom", "pos", "ref", "alt"], how="left")
            .select([*feature_cols, "index"])
            .unique(maintain_order=True)
        )
        if "region" not in feature_df.columns:
            feature_df = feature_df.with_columns(pl.col(feature_cols[0]).alias("region"))
        adata.uns["feature"] = pd.DataFrame(feature_df.to_dict(as_series=False))

        # region_snp_dict = dict(
        #     df.join(snp_df, on=["chrom", "pos", "ref", "alt"], how="left"
        #            ).group_by("region", maintain_order=True
        #                      ).agg("index").iter_rows()
        # )
        # adata.uns["region_snps"] = region_snp_dict

    # Write out count stats
    adata.uns["count_stats"] = sc_counts.stats_to_df()

    # --- Orientation flip (Issue #2): obs=SNPs/var=cells -> obs=cells/var=SNPs ---
    # Everything above assembles the historical orientation (obs=SNPs, var=barcodes)
    # EXACTLY as before, so the count VALUES are unchanged. A single transpose at the
    # end adopts the scverse/AnnData convention (obs=observations=cells,
    # var=variables=features=SNPs): X and every layer are transposed together, and the
    # obs<->var annotations are swapped (the SNP table + per-SNP ref_count/alt_count
    # move to var; the barcodes become obs_names). This is exactly transpose-invariant
    # vs the old golden (the COO/triplet multiset is identical; only axis order flips).
    adata = adata.transpose()

    # AnnData.transpose() yields CSC for the transposed CSR matrices; re-densify the
    # sparse representation back to CSR for downstream consistency with the producer's
    # prior CSR contract (callers/analyzer index rows = cells).
    if hasattr(adata.X, "tocsr"):
        adata.X = adata.X.tocsr()
    for _layer in adata.layers:
        _mat = adata.layers[_layer]
        if hasattr(_mat, "tocsr"):
            adata.layers[_layer] = _mat.tocsr()

    # var_names = scverse-convention SNP id "chrom:pos:ref>alt" (the exact format the
    # haplotype module scatac_add_haplotype_layers looks up against the phased VCF).
    # Without this, var_names default to positional integers and the module's literal
    # var_names lookup silently matches nothing (n_phased=0). The integer COO key stays
    # in the var "index" column, so counts and the analyzer are unaffected.
    adata.var_names = (
        adata.var["chrom"].astype(str)
        + ":"
        + adata.var["pos"].astype(str)
        + ":"
        + adata.var["ref"].astype(str)
        + ">"
        + adata.var["alt"].astype(str)
    )

    # Orientation contract: var carries the SNP table, obs_names are the barcodes,
    # and X is (n_cells, n_SNP). These guard against a silent axis regression.
    assert {"chrom", "pos", "ref", "alt"}.issubset(set(adata.var.columns)), (
        "orientation contract: var must carry the SNP table (chrom/pos/ref/alt)"
    )
    assert list(adata.obs_names) == list(bc_dict.keys()), (
        "orientation contract: obs_names must be the cell barcodes"
    )
    assert adata.shape == (len(bc_dict), snp_df.shape[0]), (
        "orientation contract: X.shape must be (n_cells, n_SNP)"
    )

    return adata


def count_bc_snp_alleles_rust(
    bam_file: str,
    bc_dict: dict[str, int],
    snp_df: pl.DataFrame,
    sc_counts: CountStatsSC,
    threads: int | None = None,
) -> None:
    """Rust-accelerated per-cell allele counting for ALL chromosomes in one call.

    Mirrors :func:`count_bc_snp_alleles`, filling the same
    ``sc_counts.ref_count`` / ``alt_count`` / ``other_count`` defaultdicts keyed
    by ``(snp_idx, bc_idx)`` so downstream sparse-matrix assembly is unchanged.

    Passing every region in a single call lets the Rust counter parallelize
    across chromosomes via Rayon (the previous per-chromosome calls never did).

    Parameters
    ----------
    bam_file : str
        Path to BAM file with cell barcodes.
    bc_dict : dict[str, int]
        Mapping of cell barcodes to indices.
    snp_df : pl.DataFrame
        DataFrame with columns ``index``, ``chrom``, ``pos``, ``ref``, ``alt``
        for every SNP across all chromosomes.
    sc_counts : CountStatsSC
        Statistics container to update with counts (COO-filled in place).
    threads : int | None, optional
        Number of Rayon worker threads (parallelizes across chromosomes). When
        ``None``, reads ``WASP2_RUST_THREADS``; if that is unset, defaults to
        ``min(8, os.cpu_count())`` so the accelerated path is fast out-of-the-box
        (single-thread is ~1.5x slower than pysam; cross-chromosome parallelism is
        the speedup). Set ``WASP2_RUST_THREADS=1`` to force the serial path.
    """
    cpu_default = min(8, os.cpu_count() or 1)
    rust_threads_env = os.environ.get("WASP2_RUST_THREADS") if threads is None else None
    try:
        rust_threads = (
            threads
            if threads is not None
            else (int(rust_threads_env) if rust_threads_env else cpu_default)
        )
    except ValueError:
        rust_threads = cpu_default
    rust_threads = max(1, rust_threads)

    # Build region tuples: (snp_idx, chrom, pos, ref, alt) for ALL chromosomes.
    regions = list(snp_df.select(["index", "chrom", "pos", "ref", "alt"]).iter_rows())

    # Call Rust counter; min_qual=0 matches WASP2 behavior (no quality filtering)
    counter = _RustSC(bam_file)
    coo, native_stats = counter.count_bc_alleles_with_stats(regions, bc_dict, 0, rust_threads)

    # Fill the COO results into the shared accumulators keyed by (snp_idx, bc_idx)
    for snp_idx, bc_idx, ref_count, alt_count, other_count in coo:
        key = (snp_idx, bc_idx)
        if ref_count:
            sc_counts.ref_count[key] += ref_count
        if alt_count:
            sc_counts.alt_count[key] += alt_count
        if other_count:
            sc_counts.other_count[key] += other_count

    # Native diagnostics follow the same SNP-major encounter order as counting.
    # No second BAM pass or Python reference recount is needed.
    for chrom in snp_df.get_column("chrom").unique(maintain_order=True):
        stats = native_stats[chrom]
        for name, value in stats.items():
            getattr(sc_counts, name)[chrom] += value


@dataclass
class _FragmentVote:
    barcode: str
    base: str
    conflict: bool = False


def count_bc_snp_alleles(
    bam: AlignmentFile,
    bc_dict: dict[str, int],
    chrom: str,
    snp_list: Iterator[tuple[int, int, str, str]],
    sc_counts: CountStatsSC,
) -> None:
    """Count alleles at SNP positions for each cell barcode.

    Parameters
    ----------
    bam : AlignmentFile
        Open BAM file handle.
    bc_dict : dict[str, int]
        Mapping of cell barcodes to indices.
    chrom : str
        Chromosome to process.
    snp_list : Iterator[tuple[int, int, str, str]]
        Iterator of (index, pos, ref, alt) tuples.
    sc_counts : CountStatsSC
        Statistics container to update with counts.
    """
    read_set = set()  # Keep track of reads seen
    bc_set = set()

    for idx, pos, ref, alt in snp_list:
        # Defer each first call until both ends can be checked at this site.
        votes: dict[tuple[int, str, str | None], _FragmentVote] = {}
        invalid_mates = set()
        is_snv = len(ref) == len(alt) == 1
        for read in bam.fetch(chrom, pos - 1, pos):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate:
                continue
            # Check if there is a read barcode
            try:
                read_bc = str(read.get_tag("CB"))
            except KeyError:
                sc_counts.reads_skipped_no_barcode[chrom] += 1
                continue

            # If barcode not in dict
            if read_bc not in bc_dict:
                sc_counts.reads_skipped_barcode_no_index[chrom] += 1
                continue

            group = read.get_tag("RG") if read.has_tag("RG") else ""
            fragment = (bc_dict[read_bc], group, read.query_name)
            if fragment in read_set:
                sc_counts.reads_skipped_prev_counted[chrom] += 1
                continue

            if is_snv and read.is_paired and read.is_read1 == read.is_read2:
                invalid_mates.add(fragment)
                continue
            vote = votes.get(fragment)
            if vote is not None:
                sc_counts.reads_skipped_prev_counted[chrom] += 1
                if not is_snv:
                    continue

            seq = read.query_sequence
            if seq is None:
                if vote is None:
                    sc_counts.reads_skipped_no_sequence[chrom] += 1
                continue

            # Binary search for alignment position
            qpos = find_read_aln_pos(read, pos - 1)
            if qpos is None:
                if vote is None:
                    sc_counts.reads_skipped_no_aln_pos[chrom] += 1
                continue

            try:
                base = seq[qpos]
            except (TypeError, IndexError) as e:
                if vote is not None:
                    continue
                sc_counts.reads_skipped_seq_error[chrom] += 1
                logger.debug(
                    "Skipping read %s: sequence access error at %s:%d (qpos=%s): %s",
                    read.query_name,
                    chrom,
                    pos,
                    qpos,
                    e,
                )
                continue

            if vote is None:
                vote = votes[fragment] = _FragmentVote(read_bc, base)
            elif base in (ref, alt):
                if vote.base in (ref, alt) and base != vote.base:
                    vote.conflict = True
                vote.base = base

        for fragment, vote in votes.items():
            if fragment in invalid_mates:
                continue
            # A REF/ALT conflict consumes the fragment even without a count.
            read_set.add(fragment)
            if vote.conflict:
                continue
            key = (idx, fragment[0])
            if vote.base == ref:
                sc_counts.ref_count[key] += 1
            elif vote.base == alt:
                sc_counts.alt_count[key] += 1
            else:
                sc_counts.other_count[key] += 1
            bc_set.add(vote.barcode)
            sc_counts.reads_counted[chrom] += 1

        sc_counts.num_snps[chrom] += 1  # Put here in case of error
    sc_counts.num_barcodes[chrom] = len(bc_set)  # Add unique barcodes
