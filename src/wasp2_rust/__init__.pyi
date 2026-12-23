"""Type stubs for wasp2_rust - PyO3 Rust acceleration module.

This module provides high-performance implementations of bottleneck functions
for allele-specific analysis in WASP2.
"""

from typing import Any, TypedDict

__version__: str
__htslib_version__: str
RESEARCH_LINEAR: bool

def research_linear_enabled() -> bool:
    """Return True when the bounded linear dispersion optimizer is compiled in."""
    ...

def stable_betabinom(k: list[float], n: list[float], a: list[float], b: list[float]) -> list[float]:
    """Internal stable beta-binomial log probabilities."""
    ...

def compat_betaln(left: list[float], right: list[float]) -> list[float]:
    """Internal batched SciPy 1.13 positive-domain log-beta primitive."""
    ...

class UnifiedStats(TypedDict):
    """Statistics from unified pipeline execution."""

    total_reads: int
    pairs_processed: int
    pairs_with_variants: int
    pairs_with_snvs_only: int
    pairs_with_indels_only: int
    pairs_with_snvs_and_indels: int
    haplotypes_written: int
    pairs_kept: int
    pairs_keep_no_flip: int
    dropped_exceeded_max_seqs: int
    pairs_skipped_unmappable: int
    pairs_haplotype_failed: int
    orphan_reads: int
    tree_build_ms: float
    bam_stream_ms: float
    overlap_query_ms: float
    pair_process_ms: float
    send_ms: float
    writer_thread_ms: float

class ImbalanceResult(TypedDict):
    """Result from allelic imbalance analysis."""

    region: str
    ref_count: int
    alt_count: int
    N: int
    snp_count: int
    null_ll: float
    alt_ll: float
    mu: float
    lrt: float
    pval: float
    fdr_pval: float

class OffsetImbalanceResult(ImbalanceResult):
    """Result from capture-offset allelic imbalance analysis."""

    pval_marg: float
    fdr_pval_marg: float
    pval_sup: float
    fdr_pval_sup: float

class _DispersionFitDiagnostics(TypedDict, total=False):
    """Optional optimizer diagnostics supplied by the Rust backend."""

    fit_status: str
    optimizer: str
    optimizer_status: str | int
    optimizer_converged: bool
    optimizer_iterations: int
    optimizer_evaluations: int
    optimizer_objective: float

class DispersionFit(_DispersionFitDiagnostics):
    """Dispersion parameters fitted from independent observations."""

    method: str
    rho: float | None
    linear_d1: float | None
    linear_d2: float | None
    linear_depth_center: float | None
    linear_depth_scale: float | None
    n_observations: int
    numeric_policy: str

class ImbalanceRun(TypedDict):
    """One independent analysis run with fitted or fixed nuisance parameters."""

    results: list[ImbalanceResult]
    method: str
    rho: float | None
    linear_d1: float | None
    linear_d2: float | None
    linear_depth_center: float | None
    linear_depth_scale: float | None
    n_observations: int
    requested_phased: bool
    effective_phased: bool
    nuisance_source: str
    exact_snv: bool
    pvalue_method: str
    numeric_policy: str

class VariantSpan(TypedDict):
    """Variant span information from intersection parsing."""

    chrom: str
    start: int
    stop: int
    vcf_start: int
    vcf_stop: int
    mate: int
    hap1: str
    hap2: str

class MultiSampleVariantSpan(TypedDict):
    """Multi-sample variant span information."""

    chrom: str
    start: int
    stop: int
    vcf_start: int
    vcf_stop: int
    mate: int
    ref_allele: str
    alt_allele: str
    sample_alleles: list[tuple[str, str]]

class BamCounter:
    """Fast BAM allele counter using Rust/htslib."""

    def __init__(self, bam_path: str) -> None: ...
    def count_alleles(
        self,
        regions: list[tuple[str, int, str, str]],
        min_qual: int = 0,
        threads: int = 1,
    ) -> list[tuple[int, int, int]]: ...
    def count_direct_fragments(
        self,
        sites: list[tuple[str, int, str, str, list[tuple[str, str]]]],
        barcodes: list[str] | None = None,
        min_qual: int = 0,
    ) -> list[tuple[int, int, str, str, str, str]]: ...
    def count_indels_context(
        self,
        sites: list[tuple[str, int, str, str, list[tuple[str, str]]]],
        min_qual: int = 0,
        trace: bool = False,
    ) -> tuple[list[list[int]], list[tuple[int, str, str, str, str]]]: ...

class BamCounterSC:
    """Native per-cell counts and chromosome-level QC diagnostics."""

    def __init__(self, bam_path: str) -> None: ...
    def count_bc_alleles(
        self,
        regions: list[tuple[int, str, int, str, str]],
        bc_dict: dict[str, int],
        min_qual: int = 0,
        threads: int = 1,
    ) -> list[tuple[int, int, int, int, int]]: ...
    def count_bc_alleles_with_stats(
        self,
        regions: list[tuple[int, str, int, str, str]],
        bc_dict: dict[str, int],
        min_qual: int = 0,
        threads: int = 1,
    ) -> tuple[list[tuple[int, int, int, int, int]], dict[str, dict[str, int]]]: ...

# Test function
def sum_as_string(a: int, b: int) -> str:
    """Simple test function to verify PyO3 is working."""
    ...

# BAM-BED intersection functions
def intersect_bam_bed(bam_path: str, bed_path: str, out_path: str) -> int:
    """Intersect BAM reads with variant BED file using coitrees."""
    ...

def intersect_bam_bed_multi(
    bam_path: str,
    bed_path: str,
    out_path: str,
    num_samples: int,
) -> int:
    """Intersect BAM reads with multi-sample variant BED file."""
    ...

# Mapping-only SNV genotypes with phase sets
def single_sample_snv_bed(
    vcf_path: str,
    bed_path: str,
    sample: str,
    phased: bool | None = None,
    biallelic_only: bool = True,
) -> tuple[int, int]: ...
def multi_sample_snv_bed(
    vcf_path: str,
    bed_path: str,
    samples: list[str],
    biallelic_only: bool,
) -> None: ...

# VCF/BCF to BED conversion
def vcf_to_bed_py(
    vcf_path: str,
    bed_path: str,
    samples: list[str] | None = None,
    het_only: bool = True,
    include_indels: bool = False,
    max_indel_len: int = 10,
    include_genotypes: bool = True,
    biallelic_only: bool = True,
) -> int:
    """Convert VCF/BCF to BED format using noodles."""
    ...

# Intersection parsing functions
def parse_intersect_bed(intersect_bed: str) -> dict[bytes, list[VariantSpan]]:
    """Parse intersection BED file."""
    ...

def parse_intersect_bed_multi(
    intersect_bed: str,
    num_samples: int,
) -> dict[bytes, list[MultiSampleVariantSpan]]:
    """Parse multi-sample intersection BED file."""
    ...

# Remapping functions
def remap_chromosome(
    bam_path: str,
    intersect_bed: str,
    chrom: str,
    out_r1: str,
    out_r2: str,
    max_seqs: int = 64,
    insert_qual: int = 30,
) -> tuple[int, int]:
    """Remap paired-end reads for a single chromosome."""
    ...

def remap_chromosome_multi(
    bam_path: str,
    intersect_bed: str,
    chrom: str,
    out_r1: str,
    out_r2: str,
    num_samples: int,
    max_seqs: int = 64,
) -> tuple[int, int]:
    """Remap paired-end reads for a single chromosome (multi-sample)."""
    ...

def remap_chromosome_multi_single(
    bam_path: str,
    intersect_bed: str,
    chrom: str,
    out_fq: str,
    num_samples: int,
    max_seqs: int = 64,
) -> tuple[int, int]:
    """Remap single-end reads for a single chromosome (multi-sample)."""
    ...

def remap_all_chromosomes(
    bam_path: str,
    intersect_bed: str,
    out_r1: str,
    out_r2: str,
    max_seqs: int = 64,
    parallel: bool = True,
    num_threads: int = 0,
    insert_qual: int = 30,
    telemetry: dict[str, int] | None = None,
) -> tuple[int, int]:
    """Remap paired-end reads across all chromosomes."""
    ...

def remap_all_chromosomes_single(
    bam_path: str,
    intersect_bed: str,
    out_fq: str,
    max_seqs: int = 64,
    parallel: bool = True,
    num_threads: int = 0,
    insert_qual: int = 30,
    telemetry: dict[str, int] | None = None,
) -> tuple[int, int]:
    """Remap single-end reads across all chromosomes."""
    ...

# BAM filtering functions
def filter_bam_wasp(
    to_remap_bam: str,
    remapped_bam: str,
    remap_keep_bam: str,
    keep_read_file: str | None = None,
    threads: int = 1,
    same_locus_slop: int = 0,
    expected_sidecar: str | None = None,
    is_paired: bool | None = None,
) -> tuple[int, int, int]:
    """Filter BAM reads using WASP mapping filter."""
    ...

def filter_bam_wasp_with_sidecar(
    to_remap_bam: str,
    remapped_bam: str,
    remap_keep_bam: str,
    keep_read_file: str | None = None,
    threads: int = 1,
    same_locus_slop: int = 0,
    expected_sidecar: str | None = None,
    is_paired: bool | None = None,
) -> tuple[int, int, int]:
    """Filter BAM reads using WASP mapping filter with explicit sidecar argument."""
    ...

def filter_bam_by_variants_py(
    bam_path: str,
    bed_path: str,
    remap_bam_path: str,
    keep_bam_path: str,
    is_paired: bool = True,
    threads: int = 4,
) -> tuple[int, int, int]:
    """Filter BAM by variant overlap."""
    ...

# Unified pipeline functions
def unified_make_reads_py(
    bam_path: str,
    bed_path: str,
    out_r1: str,
    out_r2: str,
    max_seqs: int = 64,
    threads: int = 8,
    channel_buffer: int = 50000,
    compression_threads: int = 1,
    compress_output: bool = True,
    indel_mode: bool = False,
    max_indel_size: int = 50,
    keep_no_flip_names_path: str | None = None,
    remap_names_path: str | None = None,
    pair_buffer_reserve: int = 100000,
) -> UnifiedStats:
    """Unified single-pass make-reads pipeline."""
    ...

def unified_make_reads_parallel_py(
    bam_path: str,
    bed_path: str,
    out_r1: str,
    out_r2: str,
    max_seqs: int = 64,
    threads: int = 8,
    channel_buffer: int = 50000,
    compression_threads: int = 1,
    compress_output: bool = True,
    indel_mode: bool = False,
    max_indel_size: int = 50,
    keep_no_flip_names_path: str | None = None,
    remap_names_path: str | None = None,
    pair_buffer_reserve: int = 100000,
) -> UnifiedStats:
    """Parallel unified pipeline - processes chromosomes in parallel."""
    ...

def _internal_legacy_unified_make_reads_test_only_py(
    bam_path: str,
    bed_path: str,
    out_r1: str,
    out_r2: str,
    max_seqs: int = 64,
    threads: int = 8,
    channel_buffer: int = 50000,
    compression_threads: int = 1,
    compress_output: bool = True,
    indel_mode: bool = False,
    max_indel_size: int = 50,
    keep_no_flip_names_path: str | None = None,
    remap_names_path: str | None = None,
    pair_buffer_reserve: int = 100000,
) -> UnifiedStats:
    """Internal test-only binding for legacy unified make-reads trim invariants."""
    ...

# Analysis functions
def analyze_imbalance(
    tsv_path: str,
    min_count: int = 10,
    pseudocount: int = 1,
    method: str = "single",
    phased: bool = False,
    region_col: str | None = None,
    numeric_policy: str | None = None,
) -> list[ImbalanceResult]:
    """Analyze allelic imbalance using beta-binomial model."""
    ...

def analyze_imbalance_with_offset_py(
    tsv_path: str,
    offset_rows: list[tuple[str, int, str, str, float, float]],
    min_count: int = 10,
    pseudocount: int = 1,
    method: str = "single",
    phased: bool = False,
    region_col: str | None = None,
) -> list[OffsetImbalanceResult]:
    """Experimental opt-in offset Beta-Binomial imbalance analyzer."""
    ...

def evaluate_offset_betabinom_batch_py(
    batch: list[tuple[int, int, float, float]],
    rho: float = 0.02,
    pseudocount: float = 1.0,
) -> list[tuple[float, float, float, float]]:
    """Parallel batch evaluator for capture-offset beta-binomial tests."""
    ...

def bh_fdr_adjust_py(pvals: list[float]) -> list[float]:
    """Benjamini-Hochberg FDR p-value adjustment."""
    ...

def analyze_imbalance_run(
    tsv_path: str,
    min_count: int = 10,
    pseudocount: int = 1,
    phased: bool = False,
    region_col: str | None = None,
    method: str = "single",
    rho: float | None = None,
    linear_d1: float | None = None,
    linear_d2: float | None = None,
    linear_depth_center: float | None = None,
    linear_depth_scale: float | None = None,
    exact_snv: bool | None = None,
    numeric_policy: str | None = None,
) -> ImbalanceRun:
    """Analyze with optional fixed dispersion and archived chi-square LRT p-values."""
    ...

def fit_imbalance_dispersion(
    tsv_path: str,
    min_count: int = 10,
    pseudocount: int = 1,
    method: str = "single",
    phased: bool = False,
    region_col: str | None = None,
    numeric_policy: str | None = None,
) -> DispersionFit:
    """Fit reusable nuisance parameters from independent SNV observations."""
    ...

# Production indel combinatorics, focal-patch supplement, and repeat-completion bindings
def fast_extract_fastq_subset_py(
    fastq_r1: str,
    fastq_r2: str,
    wanted_qnames: list[str],
    out_tsv_path: str,
    compute_overlap: bool,
    out_k2_r1: str | None = None,
    out_k2_r2: str | None = None,
) -> dict[str, Any]:
    """Extract a subset of paired FASTQ records matching wanted query names."""
    ...

def prepare_combinatorics_queries_batch_py(
    clusters: list[dict[str, Any]],
    fragments: list[dict[str, Any]],
    constructor: str = "twin5p",
    insert_qual: int = 20,
    num_threads: int = 4,
    engine_config: dict[str, Any] | None = None,
) -> Any:
    """Prepare counterfactual combinatorics remap queries in batch."""
    ...

def evaluate_combinatorics_remap_batch_py(
    clusters: list[dict[str, Any]],
    fragments: list[dict[str, Any]],
    constructor: str = "twin5p",
    background_policy: str = "marginalized",
    insert_qual: int = 20,
    num_threads: int = 4,
    decoy_windows_are_unidirectional: bool = False,
    engine_config: dict[str, Any] | None = None,
) -> Any:
    """Evaluate remapped counterfactual combinatorics fragments in batch."""
    ...

def merge_and_clamp_decoy_intervals_py(
    raw_hits: list[tuple[str, int, int]],
    contig_lengths: dict[str, int],
    decoy_pad_bp: int = 180,
    max_windows: int = 64,
) -> tuple[bool, list[tuple[str, int, int]]]:
    """Merge, pad, clamp, and cap decoy alignment intervals."""
    ...

def fast_extract_uncaptured_fastq_for_supplement_py(
    fq1_path: str,
    fq2_path: str,
    skip_qnames: list[str],
    out_r1: str,
    out_r2: str,
) -> int:
    """Extract uncaptured FASTQ pairs for capture-supplement alignment."""
    ...

def harvest_combinatorics_bam_tags_py(
    bam_path: str,
    valid_target_lids: list[str],
    pure_snvs: list[tuple[str, int, str, str, str]],
    is_joint: bool = False,
    threads: int = 1,
) -> tuple[list[tuple[str, str, str, bool]], list[tuple[str, str, str]]]:
    """Harvest certified WASP2 combinatorics SAM tags and joint SNV votes."""
    ...

def fit_shrunk_empirical_isize_log_pmf_py(
    isizes: list[int],
    sigma0: float = 7.5,
    beta: float = 0.03,
) -> list[float]:
    """Fit shrunk empirical insert-size log PMF table."""
    ...

def match_focal_patch_v2_csr_batch_py(
    contigs_py: list[Any],
    pairs_py: list[tuple[str, str, str, int | None]],
    num_threads: int = 6,
) -> dict[str, Any]:
    """Match paired-end reads against focal-patch-v2 CSR syncmer index."""
    ...

def fetch_fasta_windows_batch_py(
    fasta_path: str,
    intervals: list[tuple[str, int, int]],
) -> list[str]:
    """Fetch uppercase FASTA sequences for a batch of intervals."""
    ...

def merge_and_fetch_decoy_windows_py(
    fasta_path: str,
    raw_intervals: list[tuple[str, int, int]],
    pad_bp: int = 180,
    max_windows: int = 64,
) -> tuple[bool, list[str], list[str]]:
    """Merge, clamp, cap, and fetch FASTA decoy windows and labels."""
    ...

def merge_sorted_bams_and_index_py(
    keep_bam_path: str,
    extra_bam_paths: list[str],
    out_bam_path: str,
    prov_comment: str,
    supp_fallback_bam_path: str | None = None,
    accepted_qnames: list[str] = ...,
    build_index: bool = True,
    threads: int = 1,
) -> None:
    """Merge coordinate-sorted BAMs, stamp provenance header, and optionally index."""
    ...

def sort_and_merge_small_bams_py(
    in_bam_paths: list[str],
    out_bam_path: str,
    build_index: bool = False,
    threads: int = 1,
) -> None:
    """Sort and merge small BAM files natively."""
    ...

def fast_single_pass_patch_v2_and_candidates_py(
    fq1_path: str,
    fq2_path: str,
    s0_wanted_qnames: list[str],
    skip_for_patch_qnames: list[str],
    s0_proper_pair_as_map: dict[str, int],
    csr_contigs: list[Any],
    candidate_tsv_out: str,
    bam_spliced_qnames: list[str],
    threads: int,
) -> tuple[int, float, list[Any], list[str]]:
    """Single-pass focal-patch-v2 rescue and candidate FASTQ extraction."""
    ...

def certify_repeat_incomplete_batch_py(
    fasta_path: str,
    reqs: list[tuple[dict[str, Any], dict[str, Any], str]],
    insert_qual: int = 20,
    num_threads: int = 4,
    engine_config: dict[str, Any] | None = None,
) -> tuple[list[tuple[bool, list[str]]], dict[str, Any]]:
    """Certify repeat-incomplete candidate placements against FASTA."""
    ...
