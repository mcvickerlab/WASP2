# Changelog

All notable changes to WASP2 will be documented in this file.

## [Unreleased]

### Fixed
- Bulk SNV counting now reserves a fragment name only after observing a base
  that passes the quality threshold. A skipped or deleted position can no
  longer hide evidence from a mate or a later SNV on the same chromosome.
- Verify the complete tested package bundle and signed source provenance before
  upload; require release approval before publishing provenance attestations.
- Validate historical maintenance capabilities explicitly, check fresh public
  installations monthly, and support opt-in deduplicated maintenance failure reports.
- Exercise native bulk inference against archived Python in explicit performance
  benchmarks; reject benchmark runs without measurements and extend independent
  likelihood, phase-orientation, pseudocount and thread-count regressions.
- Stabilize single-cell historical numerical precision across NumPy/SciPy versions
  using the existing Rust special-function compatibility kernel.
- Correct documentation and Galaxy backend controls, and reject incomplete
  sanity-comparison outputs before comparing values.
- Require exact-commit validation and explicit release enablement before publishing;
  add development/stable maintenance checks and native dependency monitoring.
- Restore primary/proper-mate remap filtering, multi-sample site selection and
  genotype columns, paired haplotype correspondence and reverse-read qualities.
- Restore comma/file/repeated sample and group selection; return native
  single-cell QC statistics and reject malformed barcode or empty count inputs.
- Reproduce original valid-range bulk and single-cell numerical precision while
  retaining wide storage and arithmetic safety; preserve fit/test numerical policy.
- Forward insertion qualities and align CyVCF2 export options with the common adapter.
- Build standalone HTS tools from verified patched sources and enforce security
  baselines for independently inventoried embedded native libraries.
- Prevent optional Parquet validation from hanging during Python 3.13 shutdown
  by using Arrow's native local filesystem for the read-back check.
- Reserve macOS extension header space for Conda library-path relocation.
- Refresh maintained CI actions and remove unused Python build helpers from runtime images.
- Refresh Rust HTSlib wrapper/binding patch releases and collect independent runtime
  scans and SIF checks when a build-image security gate fails.
- Resolve numeric mapping genotypes to allele sequences and label swapped FASTQs
  with the number of pairs actually written, preserving valid remapped reads.
- Preserve PGEN sample order and phase during BED export and accept the common
  variant-selection options used by counting and mapping.
- Correct supported Polars/SciPy dependency floors, position join types, Conda
  environments, Pixi tasks and the current Pixi manifest format.
- Fail installation smoke tests on missing inputs and incorrect counts, swapped
  sequences, remap decisions or single-cell matrices; reuse them for release artifacts.
- Require complete documentation imports and meaningful SBOM inventories; stage
  tested images by digest and reconcile immutable PyPI artifacts before publication.
- Provide optional Zarr/Parquet export dependencies and repair executable tutorial
  examples, sample identifiers and Singularity validation.
- Restore archived single-cell phasing fallback for mixed phased/unphased
  genotypes and require the native counter for normal single-cell counting.
- Reject overflowing bulk count, threshold, pseudocount and regional-total
  arithmetic instead of wrapping UInt32 values.
- Preserve feature membership and zero-valued analysis parameters in Nextflow
  wrappers; restore RNA annotation input. Fragment-only scATAC outputs represent
  coverage and no longer enter allelic inference without allele observations.
- Run native Nextflow process regressions and restore actual single-cell
  pipeline test discovery in CI.
- Correct tutorials, output schemas and installation guidance; remove obsolete
  planning/audit reports and empty test placeholders.
- Align the declared Rust minimum and environment locks with supported builds,
  validate the root Cargo lockfile version, declare CMake for source builds,
  and update release SIF setup.
- Compare validation count columns exactly before floating-point conversion,
  including UInt64 values above 2**53. Distinguish archived narrow CSV input
  from explicitly widened reference counts; require original valid-range compatibility.
- Document Rust counting/bulk inference and Python/SciPy single-cell inference,
  and correct the single-cell AnnData axes. Precision regressions cover balanced
  likelihoods, overflow and conditional unphased symmetry.
- Single-cell sparse counts and totals use UInt64 so H5AD output preserves values
  above 65,535. Metadata conversion no longer requires an undeclared PyArrow install.
- Automatic single-sample selection now applies the same heterozygote filtering
  and feature reindexing as explicit selection, correcting inherited Python behavior.
- Single-cell counting normalizes repeated, comma-separated and file-based sample options.
- Shared-SNP differential analysis applies minimum depth per region, as archived
  Python did. Unphased Python likelihoods preserve its sequential arithmetic while
  retaining log-space fallback for underflow. Expanded comparisons explicitly widen
  the archive's UInt16 accumulators; this also avoids incidental float32 dispatch.
- Restore archived exon/transcript/gene annotation priority and parent-grouping
  CLI aliases through the Rust bulk backend. Parse final GFF3 attributes without
  requiring a trailing semicolon and reject missing feature or parent identifiers
  before writing BED intervals.
- Donor feature deduplication uses the parsed first GT allele, as Python does.
  Original GT tokens remain available for the backend's pre-dedup phasing
  decision; fitting weights, raw counts, QC and provenance reflect retained rows.
- Cephes arithmetic follows the measured reference compiler policy: separate
  multiplication/addition for Linux x86_64 and fused operations for the macOS
  arm64 reference. Platform probes distinguish this from statistical-model changes.
- Bulk phasing retains the original genotype tokens for archived table-wide
  checks, parses numeric first alleles consistently, and rejects malformed mixed
  phased input instead of silently changing a region's likelihood. Interior
  dispersion values are no longer clipped to the endpoint regularization range.
- Full 32-run public ATAC comparisons execute archived Python on wide-integer
  DataFrames in pinned Linux CI; narrow CSV precision is checked separately, including CLI inference and donor routes. Heterogeneous donor checks cover
  both dispersion models, phasing modes and pseudocounts with independent fits.
- Container checks exercise reordered ATAC headers, region grouping, phased
  likelihoods and raw counts. Images carry package-version and source-revision
  labels; smoke tests require a matching Python/Rust distribution version.
- CLI help now reports the actual donor-local pseudocount default of 1.
- Bulk beta-binomial calculations use a SciPy 1.13.1-compatible Cephes kernel,
  reference FMA arithmetic, and NumPy float64 reductions. Unphased inference
  follows archived probability accumulation when safe and uses log-space fallback
  when products lose range. Linear fits preserve adjusted-depth coefficients in
  the existing four-field representation to avoid conversion-rounding changes.
  Strict real ATAC comparisons include raw allelic proportions.
- Bulk archive validation separately verifies symmetric unphased optima using
  retained anchor counts and independent Python objective evaluations, while
  preserving strict comparisons, raw proportions, and numerical tolerances.
- Allelic-proportion optimization uses archived Python bounded Brent defaults
  for single-SNP, phased, and unphased bulk tests, including empty-allele inputs
  with pseudocount 0. Balanced first-SNP unphased objectives can still select
  mirrored proportions across numerical libraries; no tie-breaking rule is added.
- Linear dispersion follows archived Python single-start Nelder-Mead fitting
  on pseudocounted depth, retains coefficients with a pseudocount depth-origin
  shift for exact reusable prediction. Equal depths use a unit scale; testing no longer applies
  the fitting-only predictor clip.
- Retain distinct repeated SNP count observations in donor analysis and apply
  Python phase-aware deduplication after depth filtering. SNV outputs aggregate
  retained observations per position; fitting preserves their phase identities.
- Donor feature analysis follows archived Python phasing fallback for missing,
  identical, or nonnumeric GT after depth filtering, without converting allele
  strings. Provenance records requested and effective phase per included donor.
- Donor dispersion fits retain overlapping SNP-feature observations as archived
  Python does, with separate donor-feature identities in global fits. Unique-SNP
  QC and donor eligibility counts retain their existing meanings.
- Bulk SNP counting preserves archived Python input-order priority across paired
  mates, with read names consumed before checking aligned bases at each SNP.
- Restore archived chi-square LRT p-values and first-SNP-anchored unphased
  feature likelihoods in donor-local and legacy bulk analysis.
- Default donor-local pseudocounts to 1, matching archived Python. Per-donor
  nuisance fitting and independent donor tests/BH correction remain available.
- Integrate the raw-count and single-cell layout compatibility fixes from #135.
  Exact-SNV requests are rejected rather than switching the p-value method.

### Additional changes planned for 1.5.0

### Added
- `wasp2-count count-cohort` for one-final-BAM-per-donor bulk counting with explicit
  `donor_id`/`vcf_sample` mapping, atomic locked outputs, and SHA-256 provenance manifests.
- Linear-dispersion and donor-specific-dispersion beta-binomial implementations in the Rust
  analysis API, including phased feature-level inference.
- Donor-local bulk imbalance orchestration through `wasp2-analyze find-imbalance` with explicit
  SNV or feature units, global or per-donor nuisance fitting, donor-local inference and BH
  correction, manifest pinning, and non-overwriting result, dispersion, QC, and provenance files.
- `--per-variant` / `--snv-solo` for independent SNV tests and explicit `--region_col` support
  for feature- or peak-level aggregation.
- A Rust single-cell ATAC allele counter with chromosome-parallel execution.

### Changed
- VCF conversion now selects biallelic SNVs by default; multi-allelic records require the
  explicit `--include-multiallelic` option.
- Phased inference follows archived numeric first-allele parsing after table-wide
  genotype checks; allele-string genotypes do not imply cross-SNV phase.
- `--phased` and `--region_col` are forwarded to the Rust backend; unsupported `--groupby`
  requests fail closed and direct users to `--region_col <parent_column>`.
- SNV analysis is unphased by contract, while feature analysis supports phased and unphased
  likelihoods without pooling effect inference across donors.
- Single-cell AnnData output now follows the scverse `obs=cells`, `var=variants` orientation.
- Packaging derives the Python version from installed metadata and synchronizes Cargo, pixi,
  containers, Galaxy, Nextflow, documentation, and citation metadata from one release command.
- The release workflow now builds and tests 16 wheels, a source distribution, multi-architecture
  containers, and a Singularity image before publishing, with checksums, SBOMs, and provenance.
- Manual release runs execute the same non-publishing AMD64/ARM64 container and Singularity
  preflights while registry, PyPI, and GitHub publication remain restricted to signed tags.

### Fixed
- Unphased multi-SNV likelihoods now use log-space dynamic programming to prevent underflow.
- Linear inference uses per-SNV dispersion throughout the alternative optimization, phased
  donor-specific inference uses each observation's donor dispersion, and LRTs are non-negative.
- Linear nuisance fits now standardize raw depth and persist the fitted center and scale with both
  coefficients so fixed global fits are reused exactly in every donor-local run.
- Ambiguous multi-allelic count rows are rejected instead of being silently coerced into
  biallelic SNV identities.
- Bulk counts use `UInt32`, and single-cell pseudobulk/observation sums widen safely instead of
  overflowing at 65,535; single-cell counting also works without an optional feature file.
- Count-analysis TSV parsing is header-driven, so `pos0`, `GT`, sample, and donor metadata cannot
  be mistaken for feature grouping columns.
- Galaxy wrappers now match current CLI inputs and outputs, use datasets instead of job-local JSON
  paths between jobs, and run all four functional tests successfully.
- BAM merging uses portable `samtools merge` positional output syntax supported by older samtools.
- macOS Intel installs constrain Numba to the final release line with prebuilt Intel llvmlite
  wheels, avoiding an unsupported LLVM source build during installation.

### Security
- GitHub Actions are commit-pinned with read-only default tokens, dependency review, CodeQL,
  Gitleaks, Bandit, pip-audit, cargo-audit, and strict aggregate release gates.
- Release tags must be signed, annotated, version-matched, and point to an ancestor of `master`.

### Removed
- Stale duplicate in-repository Bioconda recipe files, internal automation templates, hardcoded lab
  paths, and redundant documentation that conflicted with the maintained user guides.

## [1.4.1] - 2026-04-18

### Changed
- Restored canonical WASP filter contract in Rust counting path. Removed 6 SAM flag filters (`is_secondary`, `is_supplementary`, `is_duplicate`, `is_qcfail`, `!is_proper_pair`) introduced in the 1.2.0 migration (commit a72ffba) across `rust/src/bam_counter.rs`, `rust/src/mapping_filter.rs`, and `rust/src/bam_filter.rs`. Retained `is_unmapped` for crash safety. Restores byte-level parity with the pre-1.3.0 Python counter on STAR-aligned RNA (0/17,728 rows differ on reference donor) and within 0.10% on BWA-aligned ATAC. Callers who relied on the defensive filters should pre-filter BAMs upstream (e.g., `samtools view -F 0x904`). Aligns behavior with the canonical WASP documentation that BAM pre-filtering is the caller's responsibility (van de Geijn et al. 2015, Nat Methods 10.1038/nmeth.3582).
- `tests/test_rust_python_counting_parity.py` Python reference updated to match the new filter contract (only `unmapped` skipped).

### Fixed
- `src/mapping/intersect_variant_data.py`: removed quoted type annotation (ruff UP037) that was failing CI on master.

## [1.4.0] - 2026-02-25

### Fixed
- **14 verified bug fixes** across Python and Rust pipelines:
  - `not` → `~` on pandas Series for chromosome filtering (#50)
  - `samples[0]` truncation — pass full list instead of first element (#51)
  - `--phased`/`--region_col` forwarded to Rust analysis (#52). (`--groupby` is **not** forwarded to the Rust backend; see Unreleased.)
  - `AttributeError` on `is_gene_file` when no feature file provided (#53)
  - `NameError` on `json_dict` in mapping pipeline (#54)
  - Dead expression in `compare_ai.py` snp_cutoff calculation (#55)
  - VCF genotype Debug-format parsing fragility in Rust (#56)
  - `remap_names_path` checked in parallel fallback path (#57)
  - Removed `removed_moved` double-counting in mapping stats (#58)
  - BGZF reader fallback for standard gzip VCF files (#59)
  - uint8 → uint16 overflow in single-cell sparse matrices (#60)
  - Non-deterministic output order from parallel analysis (#62)
  - Phased check strict equality → issubset (#63)
  - `.all()` → `.any()` in GTF attribute detection (#64)
  - Phase detection reads 100 VCF records instead of 1 (#65)
- Linear model shape mismatch in analysis benchmarks
- `test_opt_prob` missing argument in test suite

### Added
- **pixi.toml** for one-command reproducible environments (`pixi install`)
- **Python 3.13** support (wheels built for 3.10–3.13)
- **Bioconda recipe** with maturin+Rust build support
- Mamba/conda installation documentation with miniforge link

### Changed
- Installation docs reordered: pixi (recommended) → pip → mamba/conda → Docker
- `release.yml` builds 16 wheels (4 Python × 4 platforms, up from 12)
- Version consistency checks cover Dockerfile and Singularity.def

## [1.3.0] - 2025-01-29

### Added
- **Nextflow pipeline ecosystem** with nf-core standards compliance
  - nf-atacseq pipeline for ATAC-seq allelic imbalance analysis
  - nf-rnaseq pipeline with validation and test suite
  - nf-scatac pipeline for single-cell ATAC-seq analysis
  - nf-outrider pipeline for WASP2+OUTRIDER integration
- **Distribution packaging** for PyPI, Bioconda, and Galaxy (#82)
- meta.yml documentation for Nextflow modules and subworkflows (#58)
- Validation test suites for all Nextflow pipelines (#51, #52, #54)

### Changed
- Nextflow modules now follow full nf-core subworkflow pattern compliance (#55, #60)
- Enhanced error handling in ATAC-seq Nextflow modules with warning logging and explicit error propagation
- Updated sample VCF test data files for better test coverage

### Fixed
- INDEL counting logic in Rust module (synced from WASP2-exp branch)
- Pandas and anndata version constraints for compatibility (#68)
- nf-core module robustness issues identified in PR review (parameter types, VCF index documentation)

## [1.2.0] - 2025-01-23

### Added
- Rust-accelerated WASP filtering (``filter-remapped``) replaces the legacy
  Python path. Benchmarks against prior Python implementation are in
  ``tests/benchmarks/``.
- INDEL support in variant processing
- bcftools and samtools added to environment.yml
- nf-test infrastructure for Nextflow modules
- Docker container support with ghcr.io publishing
- Security scanning workflow (pip-audit, cargo-audit, Bandit, Gitleaks, CodeQL)

### Fixed
- VCF→BED conversion now handles missing genotypes correctly
- CI maturin build fixed by using virtualenv
- Polars version constraint for stable API

### Changed
- Pinned pandas<2.0 and anndata<0.10 for compatibility
- Added ruff linting and pre-commit hooks for code quality
- Nextflow modules now use containerized WASP2

## [1.1.0] - 2024-11-24

### Added
- **Rust acceleration** for counting, mapping, and analysis modules (10-50x speedup)
- PyO3 bindings for seamless Python-Rust integration
- Multi-threaded BAM processing via `WASP2_RUST_THREADS` env var
- GitHub Pages documentation with PyData theme
- Validation scripts for parity testing

### Changed
- CLI now routes through Rust by default (no Python fallback for core operations)
- Updated to maturin-based build system for wheel packaging
- Modernized Sphinx docs with autodoc API generation

### Fixed
- Memory efficiency improvements in large BAM processing
- Consistent allele counting behavior across threads

## [1.0.0] - 2024-09-01

### Added
- Initial release
- Allele-specific read counting from BAM files
- WASP mapping bias correction algorithm
- Beta-binomial allelic imbalance analysis
- Single-cell allele counting support
- CLI tools: `wasp2-count`, `wasp2-map`, `wasp2-analyze`
