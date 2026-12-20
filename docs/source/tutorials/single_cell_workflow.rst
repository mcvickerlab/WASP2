Single-Cell Workflow (scATAC-seq / scRNA-seq)
=============================================

End-to-end walkthrough for barcode-scoped allele counting and group-level
allelic imbalance analysis (including differential imbalance across cell types)
in single-cell sequencing data.

.. contents:: Contents
   :local:
   :depth: 2

Assay Scope and Barcode-Scoped Fragment Accounting
--------------------------------------------------

WASP2's single-cell workflow is validated for **barcode-tagged scATAC-seq**.
While the BAM reader correctly handles spliced ``CIGAR N`` alignments,
``wasp2-count count-variants-sc`` does **not** perform UMI-aware molecule
collapsing for scRNA-seq. If you analyze scRNA-seq BAMs, deduplicate UMI
molecules upstream before allele counting.

During counting, Rust (``BamCounterSC``) enforces strict **barcode-scoped
fragment identity**:

- Every read must carry a ``CB`` SAM tag matching an entry in the barcode
  whitelist; reads without ``CB`` or absent from the whitelist are skipped.
- Fragment keys are scoped to ``(CB, RG, QNAME)`` per chromosome so each
  read pair contributes at most one count per cell and chromosome.
- PCR/optical duplicate alignments (SAM flag ``0x400``) are filtered out in
  single-cell counting.
- Paired-end mates are resolved order-independently: malformed mate flags or
  disagreeing mates (``REF`` vs. ``ALT``) withhold the entire fragment at that
  site.

Prerequisites and Inputs
------------------------

- Coordinate-sorted, indexed BAM with cell barcodes in the ``CB`` tag. Apply
  WASP mapping-bias correction prior to counting (see
  :doc:`/user_guide/mapping` and :doc:`/methods/mapping_filter`). Fragment
  coordinate files alone do not contain base-level ``REF``/``ALT`` evidence.
- Indexed donor VCF/BCF/PGEN with heterozygous biallelic variants matching the
  BAM reference coordinates.
- Feature region file: BED or MACS2 ``.narrowPeak``/``.broadPeak`` peak file.
- One-column barcode whitelist for counting (no header).
- Two-column barcode-to-group TSV for analysis (no header, tab-delimited):

.. code-block:: text

   AAACCCAAGAAACACT-1	B_cell
   AAACCCAAGAAAGCGA-1	T_cell

Derive the counting whitelist directly from the group mapping file:

.. code-block:: bash

   cut -f1 barcode_groups.tsv > barcodes.txt

Step 1 — Count alleles per cell
-------------------------------

**SNV counting (default):**

.. code-block:: bash

   wasp2-count count-variants-sc \
     sample_wasp_filtered.bam \
     variants.vcf.gz \
     barcodes.txt \
     --feature peaks.bed \
     --samples SAMPLE_ID \
     --out_file allele_counts.h5ad

**Unified SNV + Indel single-cell counting** (``--variants joint``):

When counting from a provenance-certified BAM produced by
``wasp2-map filter-remapped`` in ``--variants joint`` (or ``indel``) mode,
pass ``--variants joint`` (``--reference`` is optional for certified BAMs and
required when counting directly from an ordinary indexed BAM):

.. code-block:: bash

   wasp2-count count-variants-sc \
     sample_joint_filtered.bam \
     variants.vcf.gz \
     barcodes.txt \
     --variants joint \
     --reference genome.fa \
     --feature peaks.bed \
     --samples SAMPLE_ID \
     --out_file allele_counts_joint.h5ad

The output AnnData ``.h5ad`` stores cells in ``obs``, variants and genotypes in
``var``, sparse ``ref``, ``alt``, and ``other`` count layers of shape
``cells × variants``, sample metadata in ``uns['samples']``, and peak
membership in ``uns['feature']``.

Step 2 — Test allelic imbalance within each cell group
------------------------------------------------------

Aggregate per-cell allele counts into annotated cell-type groups and run the
beta-binomial LRT per region:

.. code-block:: bash

   wasp2-analyze find-imbalance-sc \
     allele_counts.h5ad \
     barcode_groups.tsv \
     --sample SAMPLE_ID \
     --min 10 \
     --pseudocount 1 \
     --out_file imbalance.tsv

This writes one TSV per group, such as ``imbalance_B_cell.tsv`` and
``imbalance_T_cell.tsv``. Columns are ``region``, ``num_snps``, ``mu``,
``null_ll``, ``alt_ll``, ``pval``, and ``fdr_pval``. The filename identifies
the cell group; there is no ``cell_type`` column or ``effect_size`` column in
the TSV. Pass ``--groups B_cell --groups T_cell`` to restrict analysis to
specific groups.

Phasing Selection Rules
^^^^^^^^^^^^^^^^^^^^^^^

Both ``find-imbalance-sc`` and ``compare-imbalance`` support explicit or
automatic phasing selection:

- **Default** (omit ``--phased`` and ``--unphased``): automatically checks
  retained heterozygous genotypes for the selected ``--sample``. If every
  retained heterozygote is phased (``0|1`` or ``1|0``), WASP2 runs the phased
  model; if mixed or unphased genotypes are present, WASP2 emits a warning and
  switches to the unphased model.
- **Explicit** ``--phased``: strictly requires all retained heterozygotes to
  be phased (``0|1`` or ``1|0``). Fails closed with a parameter error if any
  retained heterozygote is unphased or if genotypes are absent.
- **Explicit** ``--unphased``: ignores phase and treats all haplotype
  orientations as equally likely.

.. code-block:: bash

   # Strictly phased run (fails closed if any retained heterozygote is unphased)
   wasp2-analyze find-imbalance-sc \
     allele_counts.h5ad \
     barcode_groups.tsv \
     --sample SAMPLE_ID \
     --phased \
     --min 10 \
     --out_file imbalance_phased.tsv

Step 3 — Test differential imbalance between groups
---------------------------------------------------

Use ``compare-imbalance`` to test whether allelic imbalance differs
significantly between pairs of cell groups:

.. code-block:: bash

   wasp2-analyze compare-imbalance \
     allele_counts.h5ad \
     barcode_groups.tsv \
     --sample SAMPLE_ID \
     --groups B_cell \
     --groups T_cell \
     --phased \
     --min 10 \
     --pseudocount 1 \
     --out_file comparison.tsv

Key options for ``compare-imbalance``:

- ``--groups``: repeat at least twice to compare specific groups, or omit to
  compare all pairwise combinations of groups present in ``barcode_groups.tsv``.
- ``--numeric-policy``: defaults to ``centered`` for single-marker features
  with positive adjusted counts and at most 65,535 combined votes, falling back
  automatically otherwise. Pass ``--numeric-policy original-csv`` only when
  reproducing legacy CSV-precision runs.
- ``-z`` / ``--z_cutoff``: optional Z-score outlier filter removing extreme
  coverage variants and their associated regions before testing. Apply the same
  cutoff consistently across within-group and pairwise comparison runs.

One TSV is written per group pair, such as ``comparison_B_cell_T_cell.tsv``,
with columns ``region``, ``num_snps``, ``combined_mu``, ``mu1``, ``mu2``,
``null_ll``, ``alt_ll``, ``pval``, and ``fdr_pval``.

Interpretation
--------------

.. code-block:: python

   import pandas as pd

   within = pd.read_csv("imbalance_B_cell.tsv", sep="\t")
   sig_within = within.loc[within["fdr_pval"] < 0.05]
   print(sig_within[["region", "mu", "fdr_pval"]])

   diff = pd.read_csv("comparison_B_cell_T_cell.tsv", sep="\t")
   sig_diff = diff.loc[diff["fdr_pval"] < 0.05]
   print(sig_diff[["region", "mu1", "mu2", "fdr_pval"]])

``mu``, ``mu1``, ``mu2``, and ``combined_mu`` are fitted allele/haplotype
proportions in the model's regional orientation, not gene-wide ``REF``
expression fractions or log-fold changes. Comparing effect directions across
datasets requires consistent variant and haplotype orientation.

Troubleshooting
---------------

**No matching barcodes.** Verify that barcodes in ``barcodes.txt`` and
``barcode_groups.tsv`` match the BAM ``CB`` tags exactly, including 10x GEM
well suffixes such as ``-1``. Ensure neither file has a header row.

**Phased validation error.** If your VCF contains mixed phased and
unphased heterozygotes, omit ``--phased`` (automatic fallback with warning) or
pass ``--unphased`` explicitly.

**Sparse counts.** Aggregate cells into biologically coherent groups and check
per-group coverage before choosing ``--min``. WASP2 tests group-level aggregate
counts rather than individual sparse cells.

**Coverage outliers.** Use ``-z`` / ``--z_cutoff`` consistently across both
``find-imbalance-sc`` and ``compare-imbalance`` when extreme-depth artifact
regions are present.

See Also
--------

- :doc:`/user_guide/single_cell` — barcode validation and AnnData schema
- :doc:`/user_guide/analysis` — statistical models and full CLI reference
- :doc:`/methods/mapping_filter` — mapping-bias filter and fragment accounting
- :doc:`/tutorials/bulk_workflow` — bulk RNA-seq / ATAC-seq SNV and joint workflows
