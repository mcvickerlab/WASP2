WASP2: Allele-Specific Analysis
================================

.. image:: https://img.shields.io/pypi/v/wasp2
   :target: https://pypi.org/project/wasp2/
   :alt: PyPI

.. image:: https://github.com/mcvickerlab/WASP2/actions/workflows/ci.yml/badge.svg
   :target: https://github.com/mcvickerlab/WASP2/actions
   :alt: Tests

WASP2 is a comprehensive suite of tools for unbiased allele-specific analysis of next-generation sequencing data. It addresses reference bias in read mapping and provides statistical methods for detecting allelic imbalance.

Features
--------

* **Unbiased SNV & Indel Mapping**: WASP allele-swapping for SNVs
  (van de Geijn et al. 2015, Nat Methods 10.1038/nmeth.3582) plus unified
  SNV + 1–20 bp indel combinatorics (``--variants joint``) with
  ``focal-patch-v2`` capture rescue and strict GRCh38 ``.alt`` projection
* **Allele Counting**: Rust-accelerated bulk, cohort, and genotype-aware
  SNV/indel counting with provenance verification
* **Statistical Analysis**: Beta-binomial likelihood-ratio tests with global
  (``--model single``) and bounded endpoint-logit depth-dependent
  (``--model linear``) dispersion models
* **Single-Cell Support**: Barcode-scoped fragment accounting and group-level
  / differential allelic imbalance inference for scATAC-seq
* **Rust-Accelerated**: Native ``wasp2_rust`` BAM filtering, counting, Pair-HMM
  scoring, and bulk statistical inference for large cohorts

Quick Start
-----------

Install via Bioconda (includes ``samtools``, ``bcftools``, and ``bedtools``) or pip:

.. code-block:: bash

   mamba install --strict-channel-priority -c conda-forge -c bioconda wasp2
   # Or Python package + Rust extension only:
   pip install wasp2

1. Correct mapping bias (generate swapped reads, re-align with your original aligner, then filter):

.. code-block:: bash

   wasp2-map make-reads sample.bam variants.vcf.gz -s sample1 -o remap_dir

   # Re-align remap_dir/*_swapped_alleles_r1.fq and r2.fq with the same aligner
   # and settings used for sample.bam, sort/index to remapped.bam, then filter:

   wasp2-map filter-remapped remapped.bam \
     -j remap_dir/sample_wasp_data_files.json \
     -o filtered.bam

2. Count alleles from the WASP-filtered BAM:

.. code-block:: bash

   wasp2-count count-variants filtered.bam variants.vcf.gz -s sample1 --out_file counts.tsv

3. Analyze allelic imbalance:

.. code-block:: bash

   wasp2-analyze find-imbalance counts.tsv -o ai_results.tsv

Documentation
-------------

.. toctree::
   :maxdepth: 2
   :caption: Getting Started

   installation
   choosing_workflow
   faq

.. toctree::
   :maxdepth: 2
   :caption: User Guide

   user_guide/counting
   user_guide/mapping
   user_guide/analysis
   user_guide/single_cell

.. toctree::
   :maxdepth: 2
   :caption: Tutorials

   tutorials/bulk_workflow
   tutorials/single_cell_workflow

.. toctree::
   :maxdepth: 2
   :caption: Statistical Methods

   methods/mapping_filter

.. toctree::
   :maxdepth: 2
   :caption: API Reference

   api/counting
   api/mapping
   api/analysis

.. toctree::
   :maxdepth: 1
   :caption: Development

   development
   changelog

Citation
--------

If you use WASP2 in your research, please cite the software metadata in
`CITATION.cff <https://github.com/mcvickerlab/WASP2/blob/master/CITATION.cff>`_
alongside the original WASP method publication:

   van de Geijn, B., McVicker, G., Gilad, Y., & Pritchard, J. K. (2015).
   WASP: allele-specific software for robust molecular quantitative trait locus discovery.
   *Nature Methods*, 12(11), 1061–1063. https://doi.org/10.1038/nmeth.3582

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
