Installation
============

Published Packages
------------------

Package registries and container tags may lag behind ``dev``. This source
branch targets the unreleased 1.5.0 version; installing a published package
does not necessarily include its changes. ``dev`` contains integrated changes;
unmerged release candidates require the reviewed candidate checkout. Local
candidate changes may not yet be available from GitHub. Record ``git rev-parse HEAD``
when testing source code: ``wasp2-count --version`` alone does not identify a commit.

Platforms
---------

Release wheels are built for Python 3.10–3.13 on Linux x86-64/ARM64 and
macOS Intel/Apple Silicon. The configured wheel tags target Linux glibc 2.28+,
macOS 13+ on Intel, and macOS 11+ on Apple Silicon. CI runs on newer operating
systems; these tag minima do not establish an executed test on every older OS.
Windows and older CPU instruction sets are not currently certified.

Via Bioconda
------------

.. code-block:: bash

   mamba install --strict-channel-priority -c conda-forge -c bioconda wasp2

Bioconda installs WASP2 together with the external command-line dependencies
required by the workflows, including ``samtools``, ``bcftools``, and
``bedtools``.

Via PyPI
--------

.. code-block:: bash

   pip install wasp2

The PyPI wheel includes the WASP2 Python package and Rust extension, but it
does not install external tools such as ``samtools``, ``bcftools``, or
``bedtools``. Install those separately before running mapping or counting.

Via Docker
----------

Select an existing published tag from the
`container registry <https://github.com/mcvickerlab/WASP2/pkgs/container/wasp2>`_.
Replace ``PUBLISHED_TAG`` below with that tag. A source version does not
guarantee that a matching container has been published.

.. code-block:: bash

   docker pull ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG

   docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-count --help
   docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-map --help
   docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-analyze --help

Via Singularity/Apptainer
-------------------------

For HPC environments that require SIF images:

.. code-block:: bash

   singularity pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
   singularity exec wasp2.sif wasp2-count --help

or with Apptainer:

.. code-block:: bash

   apptainer pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
   apptainer exec wasp2.sif wasp2-count --help

Development Installation
------------------------

Source builds require Rust 1.88 or newer, a C/C++ compiler, and libclang.
The build backend declares CMake as a build dependency. Pixi supplies these
tools together with the runtime dependencies (Pixi 0.82 or newer); published wheels do not need
the compilation toolchain.

.. code-block:: bash

   git clone --branch dev https://github.com/mcvickerlab/WASP2.git
   cd WASP2
   pixi install
   pixi run verify
   git rev-parse HEAD

These commands install the current ``dev`` branch. For candidate validation,
check out the reviewed branch or commit before ``pixi install``. Use the existing
checkout for unpublished local candidates; cloning ``dev`` does not include them.
Keep the source checkout, compiled extension and validation results together.

Optional Export Formats
-----------------------

Zarr and Parquet exports require additional packages:

.. code-block:: bash

   pip install "wasp2[export]"

Source installations can use ``pip install -e ".[export]"``. The Docker
image includes these dependencies. H5AD export uses the base installation.

Verification
------------

.. code-block:: bash

   wasp2-count --help
   wasp2-map --help
   wasp2-analyze --help
