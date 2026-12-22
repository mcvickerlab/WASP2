Single-Cell Analysis
====================

Overview
--------

WASP2 supports barcode-based allele counting and group-level allelic imbalance
analysis via ``wasp2-count count-variants-sc``,
``wasp2-analyze find-imbalance-sc``, and ``wasp2-analyze compare-imbalance``.
The validated single-cell workflow is **scATAC-seq** (supporting SNVs,
1–20 bp indels, and joint SNV+indel panels). The native Rust counter performs
per-cell allele counting; Python/SciPy with shared Rust special-function
primitives performs single-cell imbalance and differential inference.

.. note::

   The single-cell counter does **not** perform UMI-aware molecule
   deduplication for scRNA-seq. For scRNA-seq data, deduplicate UMIs upstream
   or collapse cell clusters into pseudobulk BAMs before using bulk workflows.

Barcode-Scoped Fragment Handling (v1.5.0)
-----------------------------------------

In v1.5.0, single-cell fragment deduplication and accounting enforce strict
cell-barcode isolation:

* **Barcode-scoped fragment seen-name tracking**: both the native Rust
  single-cell counter (``BamCounterSC``) and the Python reference path scope
  fragment tracking to ``(cell barcode, chromosome)`` (and read group ``RG``
  in the unified counter). An identical read query name occurring in two
  different cell barcodes no longer suppresses the second cell's allele vote,
  while within-cell fragment deduplication and duplicate/secondary/supplementary
  record filters remain strictly preserved.
* **Order-independent mate conflict resolution**: within a cell and fragment,
  discordant primary mates (one ``REF``, one ``ALT``) withhold the vote and
  consume that fragment at the conflicting site so downstream sites cannot
  claim it.
* **Feature-level fragment conservation**: when peaks or features overlap in
  direct/joint single-cell counting, each cell's fragment contributes at most
  once per feature (recorded in ``adata.obsm["feature_ref"]`` and
  ``adata.obsm["feature_alt"]`` alongside the per-site layers).
* **Wide-integer counting**: counting and accumulation use ``uint64`` wide
  integers with overflow protection and boundary safeguards.

.. note::

   **Migration note**: if you previously counted single-cell matrices where
   read query names recurred across distinct cell barcodes, or where
   overlapping peaks require feature-level fragment conservation in joint
   mode, recount those matrices from the original alignments under v1.5.0.

Barcode File Format
-------------------

``count-variants-sc`` takes a **one-column** headerless barcode whitelist as a
positional argument. ``find-imbalance-sc`` and ``compare-imbalance`` take a
**two-column** headerless TSV mapping barcodes to cell groups. Derive the
counting whitelist from your group mapping with ``cut -f1 barcode_groups.tsv``.

Format Specification (Analysis Group Mapping)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: text

   BARCODE<TAB>CELLTYPE

**Requirements:**

* No header row
* Tab-separated (``\t``) delimiter
* Column 1: cell barcode (string matching BAM ``CB`` tags exactly)
* Column 2: cell type or cluster label (string)

**Example:**

.. code-block:: text

   CACCCAAGTGAGTTGG-1	Oligodendrocytes
   GCTTAAGCCGCGGCAT-1	Oligodendrocytes
   GTCACGGGTGGCCTAG-1	Endothelial
   AACCATGGTCACCTAA-1	Microglia
   TGAGCCGAGAAACGCC-1	Astrocytes

10X Genomics Barcodes
~~~~~~~~~~~~~~~~~~~~~

10X Chromium barcodes follow a 16-nucleotide + GEM-well suffix format (for
example, ``CACCCAAGTGAGTTGG-1``):

.. list-table::
   :header-rows: 1
   :widths: 20 25 55

   * - Chemistry
     - Barcode Length
     - Notes
   * - 10X v2
     - 16 bp
     - ~737,000 valid barcodes, older whitelist
   * - 10X v3 / v3.1
     - 16 bp
     - ~3.5 million valid barcodes, improved capture
   * - 10X Multiome
     - 16 bp
     - Paired ATAC + GEX; preserve GEM-well suffixes

**Aggregated samples:** preserve sample-specific barcode suffixes (``-1``,
``-2``, ``-3``) in both the counting whitelist and the two-column analysis
mapping. Keep any additional sample metadata in a separate file.

Barcode Format Validation
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   # Verify TAB separator (^I = TAB) and absence of a header row (portable across macOS and GNU Linux)
   head -5 barcode_groups.tsv | cat -et

   # Check that BAM CB tags match the whitelist suffix convention
   samtools view sample.bam | head -1000 | grep -o 'CB:Z:[^\t]*' | cut -d: -f3 | head
   cut -f1 barcode_groups.tsv | head

   # Count cells per group
   cut -f2 barcode_groups.tsv | sort | uniq -c | sort -rn

   # Create the one-column counting whitelist from the two-column mapping
   cut -f1 barcode_groups.tsv > barcodes.txt

Generating Barcode Files from Seurat or Scanpy
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

From Seurat (R):

.. code-block:: r

   library(Seurat)
   barcode_df <- data.frame(
     barcode = colnames(seurat_obj),
     cell_type = seurat_obj$cell_type
   )
   write.table(
     barcode_df,
     file = "barcode_groups.tsv",
     sep = "\t",
     quote = FALSE,
     row.names = FALSE,
     col.names = FALSE
   )

From Scanpy (Python):

.. code-block:: python

   import pandas as pd

   barcode_df = pd.DataFrame({
       "barcode": adata.obs_names,
       "cell_type": adata.obs["cell_type"],
   })
   barcode_df.to_csv(
       "barcode_groups.tsv",
       sep="\t",
       header=False,
       index=False,
   )

Single-Cell CLI Usage
---------------------

Step 1: Count Alleles per Cell (``count-variants-sc``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   # Standard SNV counting
   wasp2-count count-variants-sc \
     sample.bam \
     variants.vcf.gz \
     barcodes.txt \
     --feature peaks.bed \
     --samples SAMPLE1 \
     --out_file allele_counts.h5ad

   # Joint SNV + indel counting (1-20 bp) on an ordinary indexed BAM
   wasp2-count count-variants-sc \
     sample.bam \
     variants.vcf.gz \
     barcodes.txt \
     --variants joint \
     --reference genome.fa \
     --background-vcf full_donor.vcf.gz \
     --feature peaks.bed \
     --samples SAMPLE1 \
     --out_file allele_counts_joint.h5ad

Key options:

* ``-s`` / ``--samples``: donor sample selection (recommended: one sample at a
  time; accepts repeated flags, comma-separated names, or a file)
* ``-f`` / ``--feature`` (aliases ``--features``, ``--feat``, ``-r``,
  ``--region``, ``--regions``): BED or MACS2 ``narrowPeak`` / ``broadPeak``
  intervals
* ``--variants <snv|indel|joint>`` (default: ``snv``): variant class to count
* ``--reference <FASTA>``: indexed FASTA for ordinary BAMs in ``indel`` /
  ``joint`` mode (optional for certified WASP2 BAMs)
* ``--background-vcf <VCF>``: indexed donor VCF/BCF for ordinary BAMs in
  ``indel`` / ``joint`` mode (defaults to input VCF; rejected in ``snv`` mode)
* ``--max-indel-len <INT>``: maximum indel length in bases, 1–20 (default:
  **20**)
* ``-o`` / ``--out_file``: output AnnData ``.h5ad`` path (default:
  ``allele_counts.h5ad``)
* Legacy hidden alias ``--indels`` / ``--snps-only`` routes to
  ``--variants joint`` when ``--variants`` is ``snv``.

Step 2: Within-Group Imbalance (``find-imbalance-sc``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   wasp2-analyze find-imbalance-sc \
     allele_counts.h5ad \
     barcode_groups.tsv \
     --sample SAMPLE1 \
     --min 10 \
     --pseudocount 1 \
     --out_file imbalance_results.tsv

This writes one TSV per cell group (default ``ai_results_[GROUP].tsv``) with
columns ``region``, ``num_snps``, ``mu``, ``null_ll``, ``alt_ll``, ``pval``,
and ``fdr_pval``.

Phasing Selection Behavior (``--phased`` / ``--unphased``)
----------------------------------------------------------

Both ``find-imbalance-sc`` and ``compare-imbalance`` determine phasing after
retaining heterozygous sites for the selected ``--sample``:

* **Default (neither ``--phased`` nor ``--unphased``)**: uses **phased**
  inference whenever all retained heterozygotes are phased (every retained
  genotype is ``0|1`` or ``1|0``), **including single-orientation inputs**
  where all retained sites are ``0|1`` or all are ``1|0``. If retained
  heterozygotes contain a mix of phased and unphased calls (``0/1`` or
  ``1/0``), WASP2 automatically switches to the unphased model with a warning.
* **Explicit ``--phased``**: requires sample genotype metadata and phased
  heterozygotes (``0|1`` or ``1|0``) at every retained site; fails closed with
  exit code **2** if genotypes are missing or any retained heterozygote is
  unphased.
* **Explicit ``--unphased``**: always ignores phase and runs the unphased
  model. Pass ``--unphased`` explicitly if you need to reproduce pre-v1.5.0
  fallback behavior on single-orientation phased inputs.

Comparative Imbalance Between Cell Groups (``compare-imbalance``)
-----------------------------------------------------------------

After detecting allelic imbalance within individual cell populations, compare
imbalance **between** groups to identify cell-type-specific or
condition-dependent regulatory variation:

.. code-block:: bash

   # Compare allelic imbalance between two cell types
   wasp2-analyze compare-imbalance \
     allele_counts.h5ad \
     barcode_groups.tsv \
     --sample SAMPLE1 \
     --groups excitatory_neurons --groups inhibitory_neurons \
     --phased \
     --out_file compare_neurons.tsv

Important options for ``compare-imbalance``:

* ``-s`` / ``--sample`` / ``--samp``: select a single genotype column
  (required when the ``.h5ad`` file contains multiple samples)
* ``--groups`` / ``--group`` / ``--celltypes`` / ``--g``: groups to compare
  (accepts repeated flags, comma-separated names such as
  ``--groups B_cell,T_cell``, or a file with one group per line; requires at
  least 2 groups when provided; omitted compares all pairwise combinations).
  Order is preserved, duplicates are removed, blank entries are ignored, and
  an explicitly empty selection is rejected.
* ``--min`` / ``--min_count`` (default: **10**) and ``-p`` / ``--pseudocount``
  (default: **1**)
* ``--phased`` / ``--unphased``: phasing policy (same rules as
  ``find-imbalance-sc``)
* ``-z`` / ``--z_cutoff``: remove SNPs and associated regions whose counts
  exceed the specified Z-score cutoff (default: ``None``)
* ``-o`` / ``--out_file``: output prefix (default:
  ``ai_results_[GROUP1]_[GROUP2].tsv``)
* ``--numeric-policy <centered|original-csv>`` (default: ``centered``):

  * When omitted, single-marker shared features with positive adjusted counts
    and :math:`\le 65{,}535` combined votes use centered differential
    arithmetic, falling back automatically for multi-marker or higher-depth
    features.
  * Passing ``--numeric-policy centered`` explicitly requires one shared
    marker per region with positive adjusted counts and :math:`\le 65{,}535`
    combined votes (failing closed otherwise).
  * Passing ``--numeric-policy original-csv`` selects legacy archive
    compatibility.

Each pairwise comparison TSV contains ``region``, ``num_snps``,
``combined_mu``, ``mu1``, ``mu2``, ``null_ll``, ``alt_ll``, ``pval``, and
``fdr_pval``.

AnnData / H5AD Structure and Zarr / Parquet Workflows
-----------------------------------------------------

``wasp2-count count-variants-sc`` writes an AnnData ``.h5ad`` file shaped
``cells × variants``:

* **Main matrix (``adata.X``)**: total ``ref + alt + other`` allele counts
  (sparse CSR matrix, ``uint64``)
* **Layers (``adata.layers``)**:

  * ``ref``: reference allele counts
  * ``alt``: alternate allele counts
  * ``other``: non-REF/non-ALT allele counts
  * ``ambiguous`` and ``insufficient``: additional sparse layers emitted by
    direct/joint indel counting

* **Observations (``adata.obs``)**: cell barcodes in ``adata.obs_names``
  (group labels are joined during analysis)
* **Variables (``adata.var``)**: variant coordinates (``chrom``, ``pos``,
  ``ref``, ``alt``), selected sample genotype columns, and aggregate counts
* **Feature-conserved matrices (``adata.obsm``)**: in direct/joint single-cell
  counting with ``--feature``, ``adata.obsm["feature_ref"]`` and
  ``adata.obsm["feature_alt"]`` store feature-deduplicated counts aligned to
  ``adata.uns["feature"]``
* **Unstructured metadata (``adata.uns``)**: selected sample names
  (``adata.uns["samples"]``), count statistics, and feature-to-variant
  mapping (``adata.uns["feature"]``)

Exporting to Zarr and Parquet
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

All ``wasp2-analyze`` single-cell CLI commands read ``.h5ad`` files natively
using the base installation. To interoperate with cloud-native Zarr stores or
columnar Parquet workflows, install the optional export extra (see
:doc:`/installation`):

.. code-block:: bash

   pip install "wasp2[export]"

Then export the AnnData count matrix to Zarr and metadata or analysis tables
to Parquet in Python:

.. code-block:: python

   import anndata as ad
   import pandas as pd

   # Load WASP2 single-cell count matrix
   adata = ad.read_h5ad("allele_counts.h5ad")

   # Export sparse count matrix + annotations to Zarr
   adata.write_zarr("allele_counts.zarr")

   # Export variant metadata and feature links to Parquet
   adata.var.to_parquet("allele_counts_variants.parquet")
   if "feature" in adata.uns:
       adata.uns["feature"].to_parquet("allele_counts_features.parquet", index=False)

   # Convert imbalance results TSV to Parquet for downstream querying
   results = pd.read_csv("ai_results_B_cell.tsv", sep="\t")
   results.to_parquet("ai_results_B_cell.parquet", index=False)

Best Practices
--------------

* **Quality filtering**: filter low-quality cells, doublets, and low-TSS
  barcodes using scATAC quality metrics before generating the barcode
  whitelist.
* **Consistent cell type names**: avoid whitespace or special characters in
  group labels (these names appear in output filenames).
* **Exact barcode matching**: verify that GEM-well suffixes (such as ``-1``)
  match identically between BAM ``CB`` tags, the counting whitelist, and the
  two-column group mapping.
* **Example barcode files**: template files are available under
  ``tests/data/`` (``barcodes_example.tsv``, ``barcodes_10x_scrna.tsv``,
  ``barcodes_10x_multi_sample.tsv``, and ``barcodes_10x_hierarchical.tsv``).

See Also
--------

* :doc:`/tutorials/single_cell_workflow` — end-to-end scATAC-seq tutorial
* :doc:`analysis` — statistical models and bulk/per-donor analysis
* :doc:`counting` — bulk, cohort, and single-cell allele counting
* :doc:`/installation` — optional ``wasp2[export]`` dependencies
