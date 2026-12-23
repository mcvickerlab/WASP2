# Changelog

All notable changes to WASP2 will be documented in this file. Unreleased source
changes may not yet be available from PyPI, Bioconda, or the container registry;
for published versions and release assets, see
[GitHub Releases](https://github.com/mcvickerlab/WASP2/releases).

## [Unreleased]

*Release notes prepared for upcoming release v1.5.0.*

### Upgrading from v1.4.x to v1.5.0

| Area | v1.4.x Behavior | v1.5.0 Behavior & Action Required |
| --- | --- | --- |
| **SNV alignment filter** | Excluded unmapped reads only (`0x4`). | Primary-only (`!unmapped && !secondary && !supplementary`, SAM flag `0x904`) across standalone and joint SNV counting; recount matched comparison arms under one version. |
| **Paired-end indel rescue** | `--indel-capture-supplement` defaulted to `none`. | Defaults to `focal-patch-v2` for paired-end FASTQ `--variants indel\|joint` runs (auto-disabled for single-end / `--bam-unclipped-fallback`); pass `--indel-capture-supplement none` to disable. |
| **GRCh38 `.alt` contigs** | No `.alt` projection exemption in indel filtering. | Strict fail-closed `--alt-file` projection guard with automatic `<reference>.alt` (including symlink-sibling) discovery in `indel`/`joint` bundles; fails closed (exit code 2) if passed on SNV bundles or unreadable paths. |
| **Joint remapping phasing** | Unphased het SNVs in `--variants joint` were not explicitly rejected up front. | Explicit fail-closed safety improvement: `wasp2-map make-reads --variants joint` and certified joint counting require phased heterozygous SNVs (`0\|1`/`1\|0`) and exit 2 on unphased het SNVs (not unphased joint remapping support). Phase the VCF first, run `--variants snv` and `--variants indel` separately, or use direct ordinary-BAM `wasp2-count --variants joint` (which accepts unphased VCFs). |
| **Contig naming mismatches** | Zero shared BAM/VCF/region contigs could silently produce empty outputs. | Fails closed with exit code 2 across mapping, counting, and cohort workflows when BAM/VCF/region contigs share no overlap (harmonize `chr1` vs `1` upstream). |
| **Multi-allelic counting flag** | `--include-multiallelic` was documented ambiguously across mapping and counting. | `wasp2-count count-variants` and `count-variants-sc` reject `--include-multiallelic` with exit code 2; only `wasp2-map make-reads` accepts `--include-multiallelic`. |
| **Legacy `--no-rust` flag** | Hidden compatibility flag raised internal runtime errors or fell back. | Fails closed immediately with exit code 2 on CLI (`ValueError` in Python API); native `wasp2_rust` is required. |
| **Dispersion & numeric policy** | Unbounded linear fit; legacy single-dispersion arithmetic. | `--model linear` enables bounded endpoint-logit `research-linear` by default; `--model single` defaults to `--numeric-policy centered` with automatic wide `f64` fallback (`--numeric-policy original-csv` replays legacy archive arithmetic). |
| **Strict `--phased` checks** | Mixed/malformed genotypes under `--phased` were handled inconsistently. | Explicit `--phased` fails closed (exit code 2) on missing GT, unphased `0/1`, homozygous `0\|0`/`1\|1`, or non-numeric alleles; omit `--phased` (or pass `--unphased` in single-cell) when phase is unavailable. |
| **Single-cell `.h5ad` layout & dedup** | `obs=SNPs, var=cells` (`uint16`); fragment dedup could collide across cells. | Scverse standard `obs=cells, var=SNPs` (`UInt64` sparse counts) with barcode-scoped `(CB, chrom)` deduplication; regenerate legacy v1.4.x `.h5ad` files before running v1.5.0 `wasp2-analyze`. |

### Added
- **Genotype-aware Rust allele counting engine** supporting SNV and insertion/deletion context boundaries, quality and record-order invariance, and barcode separation (#160).
- **Direct indel and joint SNV+indel counting modes** in `wasp2-count` (`--variants indel` / `--variants joint`), accepting a reference FASTA and donor background VCF with certified input validation, target exclusions, withheld-evidence accounting, standalone-vs-joint SNV voting parity, and once-per-cell-per-feature fragment conservation across overlapping single-cell features (#162).
- **Strict fail-closed GRCh38 `.alt`-contig projection guard** (`--alt-file` in `wasp2-map filter-remapped`, auto-discovering `<reference>.alt` when present) that exempts `*_alt` BAM decoy competitors during indel filtering only when every listed competitor has a single unambiguous primary ungapped `.alt` projection covering the focal reference allele plus ±25 bp flanks with exact canonical `A/C/G/T` sequence identity, while never exempting repeat-completion competitors (#168).
- **Bounded reference linear dispersion fitting** in Rust (`research-linear` Cargo feature), with automatic `software.research_linear` recording in per-donor analysis provenance JSON (#161; enabled by default in Rust builds in #169).
- **`wasp2-count count-cohort`** for one-final-BAM-per-donor bulk counting with explicit `donor_id`/`vcf_sample` mapping, atomic locked outputs, and SHA-256 provenance manifests.
- **Donor-local bulk allelic imbalance orchestration** in `wasp2-analyze find-imbalance` with explicit SNV or feature units, global or per-donor nuisance fitting, donor-local inference and Benjamini–Hochberg FDR correction, manifest pinning, and non-overwriting result, dispersion, QC, and provenance outputs.
- **Linear-dispersion and donor-specific-dispersion beta-binomial models** in the Rust analysis API, including phased feature-level inference, plus opt-in capture-offset and context-aware beta-binomial models with an anti-double-correction guard.
- **`--per-variant` / `--snv-solo`** for independent SNV tests and explicit `--region_col` support for feature- or peak-level aggregation.
- **Chromosome-parallel Rust single-cell ATAC allele counter**, optional `wasp2[export]` (Zarr/Parquet) dependency extra, and optional `wasp2[legacy-cpu]` (`polars-lts-cpu`) extra for older x86_64 CPUs lacking AVX2/BMI2.

### Changed
- **Default bounded linear dispersion build and centered single-dispersion arithmetic**: enabled the `research-linear` Cargo feature by default in Rust builds (exposing `wasp2_rust.research_linear_enabled()`) while keeping `--model single` as the default CLI dispersion model; promoted centered arithmetic (`--numeric-policy centered`) as the default numeric policy for single-dispersion inference across CLI, Python, and PyO3 entry points, with automatic fallback to wide `f64` arithmetic when inapplicable (linear dispersion, adjusted depth > 65,535, non-positive adjusted counts, capture offsets, or experimental context calibration), fail-closed validation on explicit `--numeric-policy centered`, and `--numeric-policy original-csv` retained for legacy archive replay (#169).
- **Default `focal-patch-v2` indel capture supplement**: promoted `--indel-capture-supplement` default from `none` to `focal-patch-v2` for paired-end FASTQ `--variants indel` and `--variants joint` runs in `wasp2-map make-reads` (moving the option into standard options while keeping `none` and `focal-patch` selectable); automatically disables capture supplement when omitted for single-end or `--bam-unclipped-fallback` runs while failing closed when explicitly requested with incompatible inputs (#167).
- **Unified primary-only SNV fragment voting**: grouped SNV evidence by `(RG, query_name)` within each counting unit (resolving cell barcode `CB` first in single-cell data), restricted standalone and joint SNV counting to mapped primary alignments (`!unmapped && !secondary && !supplementary`) while preserving assay-specific duplicate policies (bulk SNVs admit duplicates; single-cell SNVs exclude them; direct indels exclude duplicates and QC-failed records in both modes), and applied order-independent fragment reduction where binary `REF`/`ALT` overrides `OTHER`, conflicting `REF`/`ALT` calls withhold the vote, and paired reads with invalid end flags withhold the fragment (#160, #162). *Compatibility note:* excluding secondary and supplementary alignments intentionally changes counts at multimapping loci (such as pseudogenes in RNA-seq); keep historical results versioned separately and recount matched comparison arms under one eligibility rule.
- **Strict donor-scope CLI validation**: `wasp2-analyze find-imbalance` rejects explicit donor-only options (`--unit`, dispersion scope, donor observation threshold, or expected manifest digest, even when passed with default values) outside `--scope per-donor`, and requires `--unit` for per-donor runs (#156).
- **Grouped single-cell phasing selection**: `find-imbalance-sc` and `compare-imbalance` determine phasing after retaining heterozygotes—using phased inference automatically whenever all retained calls are phased (even with a single orientation, `0|1` or `1|0`), falling back to unphased on mixed phased/unphased calls, and failing closed when `--phased` is explicitly requested on unavailable or incompatible genotypes. Pass `--unphased` explicitly to reproduce the prior single-orientation fallback (#154).
- **Clarified CLI help and option panels**: refined help text and panel grouping across all eight CLI commands (`make-reads`, `filter-remapped`, `count-variants`, `count-variants-sc`, `count-cohort`, `find-imbalance`, `find-imbalance-sc`, `compare-imbalance`) while preserving all existing commands, option aliases, and runtime behavior (#163).
- **Biallelic SNV default and backend forwarding**: VCF conversion selects biallelic SNVs by default (`wasp2-map make-reads` accepts `--include-multiallelic`, whereas `wasp2-count count-variants` and `count-variants-sc` reject `--include-multiallelic` with exit code 2 because per-ALT conversion does not establish a supported multiallelic imbalance model); bulk `find-imbalance` forwards `--phased`, `--region_col`, and `--groupby` (`region_col = groupby or region_col`) to the Rust backend, while `--scope per-donor` rejects `--groupby` and `--per-variant` in favor of explicit `--unit` and `--region_col`. SNV analysis is unphased by contract, whereas feature analysis supports phased and unphased likelihoods without pooling effect inference across donors.
- **Single-cell AnnData orientation and wide integer storage**: single-cell AnnData output follows the scverse `obs=cells`, `var=variants` convention with `UInt64` sparse counts and totals (preserving values above 65,535), and bulk counts use `UInt32` with checked arithmetic against overflow.
- **Unified release versioning and packaging**: Python package version is derived from installed metadata (`rust/Cargo.toml`) and synchronized across Cargo, Pixi, containers, Galaxy, Nextflow, docs, and `CITATION.cff` via `scripts/release_version.py`; release automation builds and validates 16 wheels, a source distribution, multi-architecture containers, and a Singularity image with checksums, SBOMs, and signed provenance attestations.

### Fixed
- **Independent single-cell fragment names across cell barcodes**: scoped fragment deduplication to `(cell barcode, chromosome)` in both the native Rust single-cell counter and Python reference so an identical query name in two distinct cells no longer suppresses the second cell's allele vote (#153).
- **Consistent phased genotype validation across bulk, donor, and calibration analyses**: accepted complete `0|1`/`1|0` phased sets (including single-orientation inputs) under explicit phasing, rejected incompatible retained genotypes across bulk, eligible donor features, and calibration, and ensured donors below the minimum observation threshold cannot invalidate eligible donors (#157).
- **Donor phase blocks, multiallelic indices, and SNV projection in remapping**: preserved donor-specific phase blocks and selected allele indices across Rust and Python SNV remapping (`VCF`, `BCF`, and `PGEN` inputs), resolved selected alleles at live variant records, required an aligned query base at each SNV, rejected unsupported alleles at mixed sites, preserved consistent overlapping mate pairs, and handled undeclared valid contigs cleanly (#158).
- **Deterministic resolution of conflicting SNV mate evidence**: resolved `REF`/`ALT` disagreements between eligible opposite primary mates deterministically at the first usable SNV in both Rust and Python counters—withholding the vote and consuming the fragment at the conflicting site—and prevented a mate with missing base quality from cancelling a qualified mate under a positive quality threshold (#159).
- **Quality-gated bulk SNV fragment reservation**: bulk SNV counting reserves a fragment name only after observing a base that passes the quality threshold, so a skipped or deleted position can no longer hide evidence from a mate or a later SNV on the same chromosome (#145).
- **Beta-binomial numerical stability and cross-platform precision**: stabilized high-concentration/depth beta-binomial calculations, log-space dynamic programming for unphased multi-SNV likelihoods, exact balanced optimum for a single shared marker, SciPy-compatible Cephes special functions across NumPy/SciPy versions and platforms, non-negative LRTs, and reusable linear-dispersion standardization.
- **Counting, annotation, and input parsing correctness**: enforced header-driven TSV parsing in count analysis, rejected ambiguous multi-allelic count rows and malformed/empty single-cell inputs, restored exon/transcript/gene annotation priority and GFF3 final-attribute parsing, normalized repeated/comma/file sample selection, preserved PGEN sample order and phase during BED export, fixed donor-local pseudocount default (`1`), and ensured single-cell counting works without an optional feature file.
- **Fail-closed contig, joint-phasing, and CLI validation hardening**: added fail-closed BAM/VCF/region contig-mismatch checks across mapping, counting, and cohort workflows, explicit exit-code-2 rejection of unphased heterozygous SNVs in `wasp2-map make-reads --variants joint` and certified joint counting, symlink-sibling `<reference>.alt` auto-discovery and strict `--alt-file` scope validation, and fail-closed rejection of invalid CLI option combinations (#180).
- **CLI validation ergonomics, zero-row outputs, and user-guide alignment**: normalized user-data validation errors (empty/missing/malformed count tables, sidecars, BED/GTF files, zero-overlap regions, missing `bedtools`/`.bai`/`pgenlib`, and `--no-rust`) to exit code 2 across all three CLIs while preserving internal `RuntimeError` propagation, ensured zero-row `find-imbalance` outputs emit properly headered TSVs, enabled float `--z_cutoff` with `--zscore_boundary` alias in single-cell CLIs, and synchronized CLI help and user guides (#182).
- **Workflow, packaging, and platform compatibility**: aligned Galaxy wrappers and functional tests with current CLI contracts; preserved Nextflow feature membership, zero-valued parameters, and RNA annotation inputs while excluding fragment-only scATAC coverage from allelic inference; adopted portable `samtools merge` syntax; resolved Python 3.13 Parquet export teardown hangs; constrained macOS Intel Numba to prebuilt wheels; and fixed Conda/Pixi dependency floors and macOS relocation header space.

### Performance
- **Rust mapping, counting, and analysis hot-path optimizations**: accelerated Rust remapping, BAM/competitor filtering, sequence decoding, and `focal-patch-v2` patch matching (#176); optimized bulk, single-cell, multi-sample counting, CIGAR utilities, and interval intersection (#177); precomputed `combiln`, hoisted depth shapes, parallelized linear dispersion fitting, and accelerated centered contrasts in Rust analysis (#178).
- **Python beta-binomial, combinatorics, counting, and ALT projection optimizations**: vectorized and tightened Python hot paths in `as_analysis`, `as_analysis_sc`, `count_alleles`, `combinatorics_indels`, and `alt_projection` with dedicated numerical equivalence tests (#179).
- **Faster indel VCF cluster windowing and bounded streaming for `focal-patch-v2`**: replaced quadratic linear scans in indel VCF cluster windowing with an `O(N log N)` prefix-max + `bisect` sweep-line and single-pass dropped-indel filtering while preserving bitwise-identical cluster windows and site membership; streamed uncaptured FASTQ read pairs into the Rust `focal-patch-v2` CSR syncmer index in bounded 262,144-pair chunks with GIL release and reduced peak memory retention, verified byte-identical across chunk sizes (#166).

### Security & Containers
- **Wolfi glibc multi-stage container migration**: migrated all `Dockerfile` stages (`chef`, `planner`, `rust-builder`, `hts-tools-builder`, and minimal runtime) to digest-pinned Chainguard Wolfi glibc (`cgr.dev/chainguard/wolfi-base`) with daily package cache refresh, resilient `LIBCLANG_PATH` discovery for Rust `bindgen`, single-layer wheel build cleanup, and SHA-256-verified source builds of `bedtools 2.31.1` and `bwa 0.7.18` recorded in the native SBOM inventory—preserving multi-architecture (`linux/amd64`, `linux/arm64`) non-root execution, exact scientific tool versions (Python 3.13, Rust 1.88, HTSlib/Samtools/BCFtools 1.25, pysam 0.24.1, Bowtie2 2.5.5, bedtools 2.31.1, bwa 0.7.18), and the strict `0 CRITICAL / 0 HIGH` Trivy vulnerability policy (#151).
- **Dependency security remediation and optional `[tutorials]` extra**: moved unused `scanpy` out of core dependencies into optional `wasp2[tutorials]` while preserving `anndata` single-cell support in core, bumped documentation and security audit builds to Python 3.13 with patched `docutils>=0.23.1`, and added separate advisory tracking for optional `[tutorials]` and `[benchmark]` extras (#181).
- **Supply-chain hardening and release provenance**: commit-pinned GitHub Actions with read-only default tokens, CodeQL, Gitleaks, Bandit, pip-audit, cargo-audit, CycloneDX SBOM + embedded HTSlib/Samtools security baseline verification, signed annotated release tag requirements, and exact-commit publication and provenance attestation gates before uploading artifacts.

### CI & Testing
- **Seeded scientific-invariant CI gate**: added `tests/scientific_gate.py` to CI and wheel build workflows, combining Rust `proptest` suites (donor-order invariance, phase-block independence, multiallelic indices, swap-cap determinism) with Python `Hypothesis` property tests (fragment voting and fixed-dispersion statistics) (#164).
- **Combinatorial CLI and public compatibility testing**: extended the scientific CI gate with pairwise CLI option testing (`tests/test_cli_pairwise.py`, covering 162 modeled option pairs and invalid option rejection) and public compatibility tests (`tests/test_public_compatibility.py`) verifying API-vs-CLI parity, SNV reference baseline preservation, long-vs-alias CLI equivalence, fail-closed diagnostics on empty/missing/truncated inputs, and multi-thread execution determinism (#165).
- **Scoped Release workflow matrix**: scoped the full 38-job `Release` workflow to `master` pull requests, `v*` tag pushes, and manual dry-runs rather than routine `dev` PRs—eliminating macOS runner contention while preserving all `dev` CI, build, container, security, docs, and release gates (#155).
- **Strict CI test-selection enforcement**: added fail-closed pytest selection checks in CI to catch setup-only runs, deselected tests, missing files, or early exits (#161), and added phase-switch invariance regression tests for indel capture supplement (#167).
- **HG00731 fixture verification and test hygiene**: added `scripts/verify_sanity_fixture.py`, `make test-sanity-verified`, and fail-closed `WASP2_SANITY_DATA_DIR` regular-file/checksum checks while keeping standard CI independent of external fixtures (#150), and removed source-tree `sys.path` shadowing in `tests/test_rust_bam_filter.py` so BAM tests consistently import the installed Rust extension (#152).
- **Scheduled extended stress, mutation, and scientific acceptance workflows**: added scheduled extended stress, numerical-extremes, and mutation-testing checks (`.github/workflows/ci-extended.yml`, `scripts/run_mutation_checks.py`) alongside automated scientific acceptance and performance reporting (`.github/workflows/acceptance-report.yml`, `scripts/scientific_acceptance_report.py`).

### Removed
- Stale duplicate in-repository Bioconda recipe files, internal automation templates, hardcoded lab paths, and redundant documentation that conflicted with the maintained user guides.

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
