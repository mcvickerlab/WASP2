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

See `CONTRIBUTING.md <https://github.com/mcvickerlab/WASP2/blob/dev/CONTRIBUTING.md>`_
for contribution details. Report problems using the
`issue forms <https://github.com/mcvickerlab/WASP2/issues/new/choose>`_.
