Development and Maintainer Guide
================================

This guide documents the local development setup, scientific and native test
suites, CI/release architecture, and post-handoff maintenance rules for WASP2.

.. contents:: Contents
   :local:
   :depth: 2

Setup
-----

WASP2 supports Python 3.10–3.13 and requires Rust 1.88 or newer. Install
C/C++ compilers, ``libclang``, CMake (3.14+), and the external CLI tools used
by mapping/counting workflows: ``samtools``, ``bcftools``, ``bedtools``,
``bwa``, and ``bowtie2``.

.. code-block:: bash

   git clone --branch dev https://github.com/mcvickerlab/WASP2.git
   cd WASP2
   python -m venv .venv
   source .venv/bin/activate
   pip install -e ".[dev,docs,plink]"
   pre-commit install

The clone above selects integrated ``dev``. Unmerged candidate validation must
use the reviewed candidate branch or commit before installation; unpublished
local work requires its existing checkout. Record ``git rev-parse HEAD`` with
any validation results—a shared version number does not prove identical source.

The ``dev`` extra provides ``pytest``, ``ruff``, ``basedpyright``, ``mypy``,
``build``, and security tools; ``docs`` provides Sphinx and theme dependencies;
``plink`` enables PGEN variant-source tests. Alternatively, use Pixi with
``pixi install -e dev`` and ``pixi run -e dev test`` (no reviewed Pixi lockfile
is distributed).

Rebuild the compiled Rust extension after Rust changes:

.. code-block:: bash

   maturin develop --release --manifest-path rust/Cargo.toml

Local Checks and Test Suites
----------------------------

Run formatting, linting, type checking, unit/integration tests, and scientific
invariants locally before opening a pull request:

.. code-block:: bash

   # Python linting, formatting (100-char limit), type checking, and version sync
   ruff check src tests scripts
   ruff format --check src tests scripts
   basedpyright
   python3 scripts/release_version.py --check

   # Python test suites
   pytest tests/ -v -m "not benchmark and not sanity" \
     --ignore=tests/benchmarks --ignore=tests/sanity
   pytest tests/ -v -m "not slow"

   # Rust formatting, strict clippy, and locked unit/integration tests
   cargo fmt --manifest-path rust/Cargo.toml --check
   cargo clippy --manifest-path rust/Cargo.toml --all-targets -- -D warnings
   cargo test --locked --manifest-path rust/Cargo.toml

   # Strict Sphinx documentation build (matches CI -W gate)
   make -C docs html SPHINXOPTS="-W --keep-going"

Scientific Invariant Gates
^^^^^^^^^^^^^^^^^^^^^^^^^^

In addition to general unit tests, WASP2 maintains dedicated scientific
invariant suites verifying mapping, counting, phasing, and statistical
properties:

.. code-block:: bash

   # 1. Seeded Python scientific gate (requires an installed default wheel
   #    inside an active virtualenv with dev + plink extras and hypothesis)
   python -m tests.scientific_gate

   # 2. Companion native Rust scientific mapping suite
   cargo test --locked --manifest-path rust/Cargo.toml --test scientific_mapping

``python -m tests.scientific_gate`` verifies that ``analysis``, ``counting``,
``mapping``, and ``wasp2_rust`` resolve from the active virtual environment
with the bounded endpoint-logit linear solver enabled (``RESEARCH_LINEAR``),
executes seeded scientific property tests and pairwise CLI contract tests, and
fails closed if any test is skipped or deselected.

Parity and Historical Numerical Contracts
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Parity tests compare native counting and bulk inference against explicit Python
references. Preserve the statistical contract and keep legacy ``original-csv``
precision limitations distinct from ``centered`` and ``wide`` results.

Historical inference tests execute the frozen Python archive with
``numpy==1.26.4`` and ``scipy==1.13.1``. In environments with other versions,
live-reference tests are skipped while frozen-output regressions remain active.
A skipped reference test is not evidence of compatibility—never regenerate
expected results from the native implementation or loosen tolerances to accept
a dependency update.

Single-cell statistical orchestration remains Python/SciPy with shared Rust
special-function primitives. A peak or gene can contain multiple biallelic
variants; preserve first-variant orientation where the archived unphased
likelihood uses it.

CI, Release, and Maintenance Architecture
-----------------------------------------

WASP2 organizes GitHub Actions into three tiers so pull requests remain fast
while release artifacts and long-term dependency drift remain strictly gated.

PR-Time Gates
^^^^^^^^^^^^^

Every pull request targeting ``dev`` or ``master`` runs:

- **CI** (``.github/workflows/ci.yml``): Python ``ruff check`` /
  ``ruff format --check`` and ``scripts/release_version.py --check``; Linux
  ``amd64``/``arm64`` test matrix across Python 3.10–3.13 (including minimum
  scientific dependency pins and historical ``numpy==1.26.4`` /
  ``scipy==1.13.1`` parity checks); ``Rust Tests`` (``cargo test --locked``,
  MSRV Rust 1.88.0 check, ``cargo clippy --all-targets -- -D warnings``,
  ``cargo fmt --check``); and ``Bounded linear reference wheel`` validation on
  both architectures.
- **Build** (``.github/workflows/build.yml``): compiles and smoke-tests Linux
  and macOS release wheels (``maturin build --locked --release``,
  ``twine check``, ``scripts/container_smoke_test.sh``) and runs
  ``python -m tests.scientific_gate`` against the installed Linux wheel on
  pull requests.
- **Container CI** (``.github/workflows/docker.yml``): builds dual-arch
  (``linux/amd64``, ``linux/arm64``) Wolfi/Chainguard glibc multi-stage images,
  verifies OCI labels and inference invariants, generates and audits CycloneDX
  SBOMs (``container-sbom.cdx.json`` plus linked native libraries), and scans
  builder and runtime images with Trivy.
- **Documentation** (``.github/workflows/docs.yml``): builds Sphinx docs with
  ``make html SPHINXOPTS="-W --keep-going"`` (any RST warning fails CI),
  verifies generated API anchors (``api/counting.html``, ``api/analysis.html``,
  ``api/mapping.html``), and deploys GitHub Pages on pushes to ``master``.
- **Ecosystem** (``.github/workflows/ecosystem.yml``): lints and tests Galaxy
  wrappers, Nextflow stub pipelines (``nf-test``), and Nextflow native process
  regressions.
- **Security** (``.github/workflows/security.yml``): Python dependency audit
  and Bandit, ``cargo audit``, full-history Gitleaks secret scanning, and
  GitHub dependency review.
- **CodeQL** (``.github/workflows/codeql.yml``): static code analysis on
  pushes, pull requests, and schedules.

Release-Gated Workflow
^^^^^^^^^^^^^^^^^^^^^^

**Release** (``.github/workflows/release.yml``) triggers on pull requests to
``master``, pushed version tags ``v*`` (verified as ancestors of
``origin/master``), and manual ``workflow_dispatch``. It validates:

- Synchronized release metadata (``scripts/release_version.py --check``, plus
  ``--release`` on ``v*`` tags requiring a finalized date and version).
- 16 platform wheels (Linux and macOS across Python 3.10–3.13 and
  architectures), an independently installed sdist, Pixi candidates, and Conda
  candidate builds.
- Dual-arch (``linux/amd64`` and ``linux/arm64``) Wolfi/Chainguard containers
  under strict Trivy vulnerability gates (**0 CRITICAL / 0 HIGH**, without
  ``ignore-unfixed``), CycloneDX SBOM generation and native-library baseline
  checks (``scripts/native_sbom.py``, ``scripts/check_sbom.py``), and
  Singularity/Apptainer ``.sif`` conversion and smoke testing.

Publication to PyPI, GHCR, and GitHub Releases is disabled unless
``WASP2_RELEASE_ENABLED`` is explicitly ``true`` and the release approval
environment gate is approved. Bioconda and Galaxy Tool Shed submissions require
separate review after PyPI publication; do not submit an unavailable source URL
as an installable release.

Scheduled Extended, Acceptance, and Maintenance Workflows
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Maintenance** (``.github/workflows/maintenance.yml``) runs on daily, weekly,
and monthly schedules (plus ``workflow_dispatch``) against immutable ``dev``
and approved published stable commits:

- **Daily**: re-runs the reusable ``CI``, ``Build``, ``Documentation``,
  ``Security``, ``CodeQL``, ``Ecosystem``, and ``Container CI`` suites against
  resolved immutable SHAs.
- **Weekly**: re-scans the approved released GHCR image digest with Trivy
  (``0 CRITICAL / 0 HIGH``) and generates upstream native dependency update
  proposals (``scripts/native_updates.py``).
- **Monthly**: tests clean public installations from PyPI, Bioconda, and GHCR
  (``scripts/public_install_check.py``).

Complementing ``maintenance.yml`` outside the fast PR loop, scheduled extended
and acceptance workflows detect deeper regressions without slowing everyday
review:

- **Extended CI** (``.github/workflows/ci-extended.yml``): runs mutation
  checks (``scripts/run_mutation_checks.py``) and stress/extreme-case test
  suites (``tests/test_stress_and_extremes.py``).
- **Acceptance Report** (``.github/workflows/acceptance-report.yml``):
  generates scheduled scientific acceptance reports
  (``scripts/scientific_acceptance_report.py``) alongside controlled-hardware
  ``archive_parity`` benchmarks and optional reviewed real-data sanity suites.

Automation may propose bounded fixes in draft pull requests, but it must never
alter frozen references, relax statistical tolerances, suppress security
findings, merge code, or publish artifacts.

Workflow Hygiene and Maintainer Rules
-------------------------------------

Future maintainers must uphold four repository-wide hygiene rules:

1. **SHA-pinned GitHub Actions**: every ``uses:`` reference in
   ``.github/workflows/*.yml`` must pin a full 40-character commit SHA with an
   inline version comment (for example,
   ``uses: actions/checkout@<40-char-sha>  # v7.0.1``). Never reference mutable
   tags or branches.
2. **Minimal workflow permissions**: declare ``permissions: contents: read`` at the
   top level of every workflow, pass ``persist-credentials: false`` to
   ``actions/checkout``, and grant write permissions (``pages: write``,
   ``id-token: write``, ``packages: write``, ``issues: write``,
   ``security-events: write``) only on the specific job that requires them.
3. **Synchronized version metadata**: ``rust/Cargo.toml`` is the single source
   of truth. Run ``python3 scripts/release_version.py --check`` before every
   PR and ``python3 scripts/release_version.py --check --release`` when cutting
   a tagged release.
4. **Safe reverse-order rollback policy**: never force-push or rewrite shared
   history on ``dev`` or ``master``. If a merged change causes a regression,
   revert commits in reverse chronological order with ``git revert``, verify
   the revert branch passes all required PR checks, and merge normally.

Performance Qualification
-------------------------

The ``archive_parity`` benchmark group compares native bulk inference with the
unchanged Python archive across one warm-up and five measured repetitions:

.. code-block:: bash

   python -m pip install -e ".[benchmark]" numpy==1.26.4 scipy==1.13.1
   RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
     python tests/benchmarks/run_benchmarks.py --groups archive_parity \
       --output-dir /path/to/validation/benchmarks --no-figures

The JSON output records input hashes, dependency versions, archive commit,
native module path/hash, source commit/dirty state, and machine metadata.
Shared CI runner timings are advisory only; compare performance and peak memory
on controlled hardware before updating published claims.

Project Layout
--------------

- ``src/mapping`` — WASP SNV remap-and-filter CLI and orchestration.
- ``src/counting`` — bulk, cohort, direct indel/joint, and single-cell counting
  CLIs and Rust bridges.
- ``src/analysis`` — bulk Rust dispatch and Python/SciPy single-cell inference.
- ``src/wasp2`` — indel/joint combinatorics engine, ``focal-patch-v2`` capture
  supplement, GRCh38 ``.alt`` projection guard, and variant I/O adapters.
- ``rust`` — compiled ``wasp2_rust`` extension (BAM filtering/counting, Pair-HMM
  combinatorics, repeat completion, and beta-binomial statistical inference).
- ``tests`` — unit, property, parity, scientific gate, and integration tests.
- ``docs`` — Sphinx documentation source and build configuration.
- ``pipelines`` — Nextflow workflows and documentation.
- ``scripts`` — release metadata sync, SBOM auditing, CPU compatibility, and
  maintenance helpers.

Optional Real-Data Sanity Checks
--------------------------------

No public sanity-data archive is currently published. To run against a reviewed
local HG00731 chromosome 21 dataset, set ``WASP2_SANITY_DATA_DIR``:

.. code-block:: bash

   WASP2_SANITY_DATA_DIR=/path/to/reviewed/data pytest tests/sanity -v

The directory must contain the BAM/VCF files, indexes, and independently
reviewed expected outputs listed in ``tests/sanity/conftest.py``. Never
generate expected outputs from the implementation under test. For a reviewed
archive, set ``WASP2_SANITY_DATA_URL`` and ``WASP2_SANITY_DATA_SHA256``, then
run ``make download-sanity-data``. Missing optional data causes skips; skipped
tests do not establish real-data validation.

Legacy CPU Compatibility and Native HTSlib Auditing
---------------------------------------------------

On older x86-64 HPC compute nodes lacking AVX2/BMI2/FMA instructions, replace
the default AVX2 Polars wheel with ``polars-lts-cpu`` using the three-step
``legacy-cpu`` installation
(``pip install "wasp2[legacy-cpu]" && pip uninstall -y polars && pip install --force-reinstall --no-deps "polars-lts-cpu>=1.0.0,<2.0"``).
From a WASP2 source checkout, run ``python scripts/check_cpu_and_polars_compat.py``
on target compute nodes before batch execution.

To audit the exact linked C HTSlib versions embedded across ``wasp2_rust``,
``pysam``, ``cyvcf2``, and CLI binaries (``samtools``, ``bcftools``), run
``python scripts/audit_linked_native_htslib.py``.

See `CONTRIBUTING.md <https://github.com/mcvickerlab/WASP2/blob/dev/CONTRIBUTING.md>`_
for contribution workflow details. Report bugs or feature requests using the
`issue forms <https://github.com/mcvickerlab/WASP2/issues/new/choose>`_.
