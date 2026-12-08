Development Guide
=====================

Setup
---------

WASP2 uses Python 3.10–3.13 and Rust 1.88 or newer. Install C/C++ compilers, libclang, CMake, and
the external tools required by the workflows: samtools, bcftools, and bedtools.

.. code-block:: bash

   git clone --branch dev https://github.com/mcvickerlab/WASP2.git
   cd WASP2
   python -m venv .venv
   source .venv/bin/activate
   pip install -e ".[dev,docs]"
   pre-commit install

The clone above selects integrated ``dev``. Unmerged candidate validation must
use the reviewed candidate branch or commit before installation; unpublished
local work requires its existing checkout. Record ``git rev-parse HEAD`` with
the validation results. A shared version number does not prove identical source.

The ``dev`` extra provides pytest, Ruff, basedpyright, mypy, build, and
security tools. Documentation dependencies are in the separate ``docs`` extra.
Alternatively, let Pixi resolve the environment with ``pixi install -e dev``.
Use ``pixi run -e dev test`` for tests. No reviewed Pixi lockfile is distributed.
Install Rust 1.88 or newer before the editable pip installation above; pip
provides its isolated Maturin/CMake build dependencies. Direct Maturin commands
also require those tools in the active environment.

Checks
----------

Ruff handles Python linting and formatting with a 100-character line limit.
Pre-commit also runs file checks, Bandit, Gitleaks, and basedpyright. Add type
annotations to new public APIs and meaningful regressions for behavior changes.

.. code-block:: bash

   ruff check src tests scripts
   ruff format --check src tests scripts
   basedpyright
   pytest tests/ -v
   pytest tests/ -v -m "not slow"
   cargo fmt --manifest-path rust/Cargo.toml --check
   cargo clippy --manifest-path rust/Cargo.toml -- -D warnings
   cargo test --manifest-path rust/Cargo.toml

Rebuild the extension after Rust changes:

.. code-block:: bash

   maturin develop --release --manifest-path rust/Cargo.toml

Parity tests compare native counting and bulk inference against explicit
Python references. Preserve the statistical contract and keep legacy precision
limitations distinct from corrected wide-integer reference results. See the
existing counting and analysis tests for fixture requirements and tolerances.

Historical inference tests execute the frozen Python archive with NumPy 1.26.4
and SciPy 1.13.1. In other environments, those live-reference tests are skipped;
the frozen-output regressions remain active. A skipped reference test is not
evidence of compatibility. Do not regenerate expected results from the native
implementation or loosen tolerances to accept a dependency update.

Native counting and bulk inference are tested through their Python interfaces.
Single-cell statistical orchestration remains Python/SciPy, with a shared native
primitive for historical numerical compatibility. A peak or gene can contain
multiple biallelic SNPs; this is distinct from a multiallelic variant at one
position. Preserve first-SNP orientation where the archived likelihood uses it.

Performance Qualification
-------------------------

The ``archive_parity`` benchmark group explicitly compares native bulk file
inference with the unchanged Python archive. It verifies counts and statistics
before and after five measured repetitions and one warm-up. Run it with the
historical numerical dependencies and an optimized native extension:

.. code-block:: bash

   python -m pip install -e ".[benchmark]" numpy==1.26.4 scipy==1.13.1
   RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
     python tests/benchmarks/run_benchmarks.py --groups archive_parity \
       --output-dir /path/to/validation/benchmarks --no-figures

The benchmark includes TSV parsing and result construction; preparation and
interpreter startup are excluded. JSON output records input hashes, dependency
versions, the archive commit, native module location, and machine information.
The loaded native binary hash and source commit/dirty state are also recorded.
These measurements do not establish alignment, single-cell, pipeline, or memory
speedups. Existing Python-only analysis benchmarks do not measure native bulk
inference. Shared CI runner timings are advisory; compare performance and peak
memory on the same controlled hardware before updating published claims.

Project Layout
------------------

* ``src/counting`` — allele counting and the Rust bridge.
* ``src/mapping`` — WASP remap-and-filter commands.
* ``src/analysis`` — bulk Rust dispatch and Python/SciPy single-cell inference.
* ``rust`` — native extension and numerical routines.
* ``tests`` — unit, regression, and integration tests.
* ``docs`` — Sphinx documentation.
* ``pipelines`` — Nextflow workflows and their documentation.

Optional Real-Data Sanity Checks
--------------------------------

No public sanity-data archive is currently published. To use a reviewed local
HG00731 chromosome 21 dataset, point the tests to its directory:

.. code-block:: bash

   WASP2_SANITY_DATA_DIR=/path/to/reviewed/data pytest tests/sanity -v

The directory must contain the BAM/VCF and their indexes plus the reviewed
expected count, FASTQ and analysis outputs listed in ``tests/sanity/conftest.py``.
Do not generate expected outputs from the implementation being evaluated.

For a reviewed archive, set ``WASP2_SANITY_DATA_URL`` and its independently
verified ``WASP2_SANITY_DATA_SHA256``, then run ``make download-sanity-data``.
``WASP2_SANITY_DATA_DIR`` can also select the extraction directory. Afterwards,
run ``pytest tests/sanity -v`` with the same directory setting. The downloader
checks the digest before extraction. Missing optional data causes skips;
skipped tests do not establish real-data validation.

Documentation
-----------------

.. code-block:: bash

   make -C docs html

The documentation workflow builds pushes and pull requests to ``dev`` and
``master``. GitHub Pages deployment uses ``master``. Update examples alongside
public interface changes and check generated pages and cross-references.

Pull Requests and Releases
------------------------------

Branch from ``dev`` and target ``dev`` for feature and fix pull requests.
Use descriptive titles and explain behavior changes and validation. Required
checks include Python 3.10–3.13, Rust, lint, documentation, and security checks.

Version metadata comes from ``rust/Cargo.toml`` via maturin. Before a release,
run ``python scripts/release_version.py --check``, then finalize the dated
changelog and citation with ``--check --release``. Development checks allow
unreleased metadata; publication checks require a matching date and version.

The release candidate workflow tests 16 wheels, an independently installed
sdist, eight Conda platform/Python combinations, native containers, and SIF
conversion. Its Conda recipe is pinned to a reviewed preparation commit; update
that pin when preparing a new recipe. Candidate builds substitute only the
tested source archive URL and checksum. Submit the published archive checksum
to Bioconda after PyPI publication; do not submit an unavailable source URL as
an installable release. Promotion to
``master`` and publication are separate release operations; an updated source
version does not establish that registry packages or images exist.

Maintenance and Publication
----------------------------

Pull requests run validation before integration into ``dev``. After review,
promote the qualified source to ``master`` and validate that exact commit again.
The release workflow checks a signed, version-matched tag against ``master``.
Publication is disabled unless ``WASP2_RELEASE_ENABLED`` is explicitly ``true``;
publishing jobs additionally depend on the release approval gate. Configure
required reviewers and branch/tag protections in GitHub, rather than assuming
that workflow YAML alone supplies those controls.

Scheduled maintenance checks explicit development and published stable commits.
Historical releases without the current maintenance contract require separate
qualification; missing capabilities must not be reported as successful tests.
Increment the maintenance contract when reusable workflows require incompatible
source layouts or interfaces.
Upstream native dependency checks generate version and checksum proposals. They
do not replace native libraries embedded in Python wheels or Rust dependencies,
and do not merge changes or publish software. Re-run scientific and installation
checks after numerical or native dependency updates.

PyPI, GHCR and GitHub release publication share a gated workflow. Bioconda and
Galaxy Tool Shed submissions need separate review. Nextflow configuration must
pin approved package versions or image digests. Verify GitHub Pages and Read the
Docs branches, versions and webhooks independently. After release, test clean
public installations and confirm each downstream channel's actual version;
partial availability is not a completed rollout.

Automation may propose bounded fixes in draft pull requests. It must not alter
frozen references, relax statistical tolerances, suppress security findings,
merge code, or publish artifacts. Maintenance failures require review; additional
agent tooling must use scoped credentials and cannot inherit publication access.
The maintenance workflow does not configure an autonomous fixer.

Legacy CPU Compatibility and Native HTSlib Auditing
---------------------------------------------------

On older x86-64 HPC compute nodes lacking AVX2/BMI2/FMA instructions, install
the optional ``legacy-cpu`` extra (``pip install "wasp2[legacy-cpu]"``) so
``polars-lts-cpu`` is used instead of the AVX2-requiring default Polars build.
Run ``python scripts/check_cpu_and_polars_compat.py`` on target compute nodes
to verify CPU ISA and Polars compatibility before batch execution.

To audit the exact linked C HTSlib versions embedded across ``wasp2_rust``,
``pysam``, ``cyvcf2``, and CLI binaries (``samtools``, ``bcftools``), run
``python scripts/audit_linked_native_htslib.py``.

See `CONTRIBUTING.md <https://github.com/mcvickerlab/WASP2/blob/dev/CONTRIBUTING.md>`_
for contribution details. Report problems using the
`issue forms <https://github.com/mcvickerlab/WASP2/issues/new/choose>`_.
