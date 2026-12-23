Installation
============

Published Packages
------------------

Package registries and container tags may lag behind ``dev``. This source
branch targets WASP2 ``1.5.0``; installing a previously published package does
not necessarily include changes from ``dev`` until ``v1.5.0`` is published.
``dev`` contains integrated changes; unmerged release candidates require their
exact reviewed checkout. Record ``git rev-parse HEAD`` when testing source
builds, as ``wasp2-count --version`` alone does not identify an unreleased
commit.

Platforms
---------

Release wheels are built for Python 3.10–3.13 across four platform targets:

* Linux x86-64 (``manylinux_2_28``)
* Linux ARM64 / aarch64 (``manylinux_2_28``)
* macOS Intel (x86-64, macOS 13.0+)
* macOS Apple Silicon (``arm64``, macOS 11.0+)

CI executes on current runners; wheel tag minima reflect the configured build
targets rather than exhaustive testing on every older OS release. Windows is
not supported. On older x86-64 HPC nodes lacking AVX2/BMI2 instructions, see
`Legacy Non-AVX2 HPC CPUs`_ below.

Via Bioconda
------------

.. code-block:: bash

   mamba install --strict-channel-priority -c conda-forge -c bioconda wasp2

Bioconda installs WASP2 together with the external command-line tools required
by mapping and counting workflows, including ``samtools``, ``bcftools``, and
``bedtools``. Bioconda builds currently target **Python 3.11 and 3.12** across
``linux-64``, ``linux-aarch64``, ``osx-64``, and ``osx-arm64``; use PyPI or a
container image if you require Python 3.10 or 3.13.

Via PyPI
--------

.. code-block:: bash

   pip install wasp2

The PyPI wheel bundles the WASP2 Python package and compiled Rust extension
(``wasp2_rust``), including single-cell support (``anndata``) and H5AD export.
It does **not** install external command-line tools such as
``samtools``, ``bcftools``, ``bedtools``, or read aligners (``bwa``, ``STAR``,
``bowtie2``); install those separately via conda/mamba or your system package
manager.

Optional Extras
~~~~~~~~~~~~~~~

WASP2 defines the following optional dependency extras in ``pyproject.toml``:

* ``wasp2[export]``: Zarr and Parquet export support (``zarr``, ``pyarrow``).
  H5AD export is included in the base installation.
* ``wasp2[plink]``: PLINK2 PGEN variant input support (``Pgenlib``).
* ``wasp2[cyvcf2]``: Optional ``cyvcf2`` VCF/BCF reader backend.
* ``wasp2[legacy-cpu]``: Installs ``polars-lts-cpu`` for older x86-64 CPUs
  without AVX2/BMI2 support.
* ``wasp2[tutorials]``: Optional single-cell tutorial dependencies (``scanpy``).
* ``wasp2[dev]``, ``wasp2[benchmark]``, ``wasp2[docs]``, ``wasp2[rust]``:
  Contributor testing, benchmarking, documentation, and local build extras.

Install one or more extras together as needed:

.. code-block:: bash

   pip install "wasp2[export,plink]"

Legacy Non-AVX2 HPC CPUs
~~~~~~~~~~~~~~~~~~~~~~~~

Standard ``polars`` wheels assume AVX2/BMI2 on Linux x86-64 and can crash with
``Illegal instruction (SIGILL)`` on older HPC compute nodes (such as Intel Ivy
Bridge SGE nodes). Because ``wasp2`` depends on ``polars`` in its base
requirements, installing ``wasp2[legacy-cpu]`` alone leaves the AVX2 ``polars``
wheel installed alongside ``polars-lts-cpu``; replace it with the three-step
command below so ``import polars`` loads the non-AVX2 runtime cleanly:

.. code-block:: bash

   pip install "wasp2[legacy-cpu]" && \
     pip uninstall -y polars && \
     pip install --force-reinstall --no-deps "polars-lts-cpu>=1.0.0,<2.0"

Avoid running subsequent ``pip install`` commands without ``--no-deps`` in that
environment, as dependency resolution may reinstall the standard AVX2
``polars`` wheel alongside ``polars-lts-cpu``.

If compiling WASP2 from source for a heterogeneous HPC cluster, do **not** set
``RUSTFLAGS="-C target-cpu=native"``. From a WASP2 source checkout, you can run
``python3 scripts/check_cpu_and_polars_compat.py`` inside a compute-node job
to verify CPU flags, ``RUSTFLAGS`` portability, and Polars execution before
launching production jobs.

Via Docker (Wolfi glibc)
------------------------

WASP2 publishes a hardened multi-stage **Wolfi glibc** multi-architecture OCI
image (``linux/amd64`` and ``linux/arm64``) at
``ghcr.io/mcvickerlab/wasp2``. It bundles Python 3.13, WASP2 with
``[export]`` extras and the default ``research-linear`` Rust extension,
HTSlib/Samtools/BCFtools 1.25, ``pysam`` 0.24.1 (HTSlib/Samtools 1.24.1),
BWA 0.7.18, bedtools 2.31.1, and Bowtie2 2.5.5, and runs as non-root user
``wasp2``.

Select an existing published tag from the
`container registry <https://github.com/mcvickerlab/WASP2/pkgs/container/wasp2>`_
and replace ``PUBLISHED_TAG`` below:

.. code-block:: bash

   docker pull ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG

   docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-map --help
   docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-count --help
   docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-analyze --help

Mount your data directory to ``/data`` when running workflows:

.. code-block:: bash

   docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/data \
     ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
     wasp2-count count-variants /data/sample.bam /data/variants.vcf.gz \
     --samples sample1 --out_file /data/counts.tsv

Via Apptainer / Singularity
---------------------------

For HPC environments using SIF images, pull directly from GHCR:

.. code-block:: bash

   apptainer pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
   apptainer exec --bind "$PWD":/data wasp2.sif wasp2-count --help

Or with Singularity:

.. code-block:: bash

   singularity pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
   singularity exec --bind "$PWD":/data wasp2.sif wasp2-count --help

You can also build a SIF locally from ``Singularity.def`` in the repository
(``apptainer build wasp2.sif Singularity.def``) or download the attested
``wasp2_<VERSION>.sif`` artifact (``linux/amd64``) attached to each GitHub
Release. See
`docs/CONTAINER_USAGE.md <https://github.com/mcvickerlab/WASP2/blob/master/docs/CONTAINER_USAGE.md>`_
for full container, platform, and supply-chain verification details.

Development Installation
------------------------

Building from source requires:

* Rust ``1.88`` or newer (``rustc`` and ``cargo``)
* A C/C++ compiler, ``cmake`` (``>=3.14``), ``libclang``, and ``pkg-config``
  (on macOS, install ``brew install llvm@19`` and set
  ``export LIBCLANG_PATH="$(brew --prefix llvm@19)/lib"`` if ``bindgen`` cannot
  locate ``libclang`` automatically)
* ``maturin`` (``>=1.9,<2.0``)

In ``rust/Cargo.toml``, the ``research-linear`` feature (bounded endpoint-logit
linear dispersion optimizer) is enabled in **default Cargo features**, so
standard source builds include it automatically without extra flags.

Using Pixi (Recommended for Development)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Pixi (``0.82`` or newer) installs the complete Rust/C toolchain, Python, and
external bioinformatics tools (``samtools``, ``bcftools``, ``bedtools``,
``htslib``, ``bwa``) in one step:

.. code-block:: bash

   git clone --branch dev https://github.com/mcvickerlab/WASP2.git
   cd WASP2
   pixi install
   pixi run verify
   git rev-parse HEAD

Using Cargo / Maturin Directly
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If you manage your own Python environment and system dependencies:

.. code-block:: bash

   git clone --branch dev https://github.com/mcvickerlab/WASP2.git
   cd WASP2
   pip install "maturin>=1.6,<2.0"
   maturin develop --release -m rust/Cargo.toml
   # Or editable install with optional extras:
   pip install -e ".[export,dev]"

For candidate validation, check out the exact reviewed branch or commit before
building and keep the source checkout, compiled extension, and validation
outputs together.

Verify Your Installation
------------------------

Confirm that all three CLI entry points work and that the Rust extension loads
with ``research-linear`` enabled:

.. code-block:: bash

   wasp2-map --help
   wasp2-count --help
   wasp2-analyze --help
   python -c "import wasp2, wasp2_rust; print(wasp2.__version__, wasp2_rust.research_linear_enabled())"

Expected Python output prints the installed version (e.g., ``1.5.0 True``).
