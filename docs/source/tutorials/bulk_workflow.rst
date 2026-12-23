Bulk Workflow (RNA-seq / ATAC-seq)
==================================

End-to-end walkthrough of WASP2 on bulk sequencing data: WASP mapping bias
correction, allele counting at regions, and beta-binomial likelihood-ratio
testing (LRT) for allelic imbalance. The same workflow applies to RNA-seq at
genes (GTF/GFF3) and ATAC-seq or ChIP-seq at peaks (BED/narrowPeak/broadPeak);
this tutorial covers both the fast **SNV-only workflow** and the **unified
SNV + Indel workflow** (``--variants joint``).

.. contents:: Contents
   :local:
   :depth: 2

Prerequisites and Inputs
------------------------

- Coordinate-sorted, indexed BAM file (``sample.bam`` + ``sample.bam.bai``)
- Indexed donor variant file (``variants.vcf.gz``, BCF, or PGEN) with
  heterozygous genotypes (phased ``0|1`` / ``1|0`` recommended for multi-variant
  regions and required for ``--phased`` inference)
- Region annotation file: GTF/GFF3 for RNA-seq genes or BED/MACS2 peak file for
  ATAC-seq/ChIP-seq
- For unified SNV + Indel mode (``--variants joint``):

  - Indexed reference FASTA (``genome.fa`` + ``genome.fa.fai``)
  - Optional GRCh38 ALT projection file (``genome.fa.alt``), auto-discovered
    when located alongside ``genome.fa``
  - Original paired-end FASTQ files (``reads_r1.fq.gz``, ``reads_r2.fq.gz``),
    or ``--bam-unclipped-fallback`` if raw FASTQs are unavailable

.. tip::

   WASP2 internally enforces primary-only alignment filtering (excluding
   unmapped ``0x4``, secondary ``0x100``, and supplementary ``0x800``; bitmask
   ``0x904``) across remap filtering (plus proper-pair checks for paired
   remapping) and counting. Bulk SNV counting admits duplicates (``0x400``),
   whereas single-cell SNV counting excludes duplicates and direct indel
   counting excludes both duplicates (``0x400``) and QC-fail (``0x200``)
   reads. To drop duplicates before bulk SNV counting, pre-filter upstream
   with ``samtools view -b -F 0x400 sample.bam > sample.dedup.bam`` (or
   ``samtools view -b -F 0xD04 sample.bam > sample.clean.bam`` to exclude
   unmapped, secondary, supplementary, and duplicate reads together).

SNV Workflow (Default)
----------------------

Step 1 — WASP mapping filter (SNV)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Reference alleles align more easily than alternate alleles, inflating reference
counts. The WASP remap-and-filter step removes reads whose mapping locus
depends on the allele they carry so that, under deterministic alignment scoring,

.. math::

   P(\text{map} \mid \text{ref}) \approx P(\text{map} \mid \text{alt})

(see :doc:`/methods/mapping_filter` and [vandeGeijn2015]_).

.. code-block:: bash

   # Step 1a: generate allele-swapped FASTQs and mapping bundle JSON
   wasp2-map make-reads \
     sample.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --out_dir wasp_snv \
     --threads 4

   # Step 1b: remap swapped reads with the SAME aligner and parameters used originally
   bwa mem -M -t 8 genome.fa \
     wasp_snv/sample_swapped_alleles_r1.fq \
     wasp_snv/sample_swapped_alleles_r2.fq \
     | samtools sort -@ 4 -o wasp_snv/sample_remapped.bam -
   samtools index wasp_snv/sample_remapped.bam

   # Step 1c: filter biased reads, merge non-overlapping reads, and index output BAM
   wasp2-map filter-remapped \
     wasp_snv/sample_remapped.bam \
     --wasp_data_json wasp_snv/sample_wasp_data_files.json \
     --out_bam wasp_snv/sample_wasp_filtered.bam \
     --threads 4

.. important::

   The remap step **must** use the same aligner, version, and alignment
   parameters as the original BAM. ``wasp2-map filter-remapped`` automatically
   merges retained remapped reads with non-overlapping reads (``keep_bam``) and
   indexes ``--out_bam`` — do not run a second manual ``samtools merge``.

Step 2 — Count alleles (SNV)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**RNA-seq at genes** (GTF/GFF3):

.. code-block:: bash

   wasp2-count count-variants \
     wasp_snv/sample_wasp_filtered.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --region genes.gtf \
     --out_file allele_counts_rna.tsv

**ATAC-seq or ChIP-seq at peaks** (BED):

.. code-block:: bash

   wasp2-count count-variants \
     wasp_snv/sample_wasp_filtered.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --region peaks.bed \
     --out_file allele_counts_atac.tsv

Output columns include ``chrom``, ``pos``, ``ref``, ``alt``, ``ref_count``,
``alt_count``, ``other_count``, genotype columns, and the region identifier
(``region`` for BED or GTF/GFF3 feature/parent columns). See
:doc:`/user_guide/counting` for ``--use_region_names``, GTF feature/parent
options, and multi-donor ``count-cohort`` bundles.

Step 3 — Test for allelic imbalance
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Run the default global beta-binomial dispersion model (``--model single``):

.. code-block:: bash

   wasp2-analyze find-imbalance \
     allele_counts_atac.tsv \
     --min 10 \
     --pseudocount 1 \
     --model single \
     --phased \
     --out_file ai_results_single.tsv

To model depth-dependent overdispersion instead, switch to the bounded
endpoint-logit linear dispersion model (``--model linear``):

.. code-block:: bash

   wasp2-analyze find-imbalance \
     allele_counts_atac.tsv \
     --min 10 \
     --pseudocount 1 \
     --model linear \
     --phased \
     --out_file ai_results_linear.tsv

Key analysis options:

- ``--phased``: use phased haplotype inference; requires phased ``0|1`` /
  ``1|0`` genotypes at every retained observation. Omit ``--phased`` for
  unphased data.
- ``--model single`` (default): global beta-binomial dispersion with default
  ``--numeric-policy centered`` (automatic ``Wide`` fallback if any region
  exceeds 65,535 adjusted reads or has zero adjusted counts; pass
  ``--numeric-policy original-csv`` only when replaying legacy CSV precision).
- ``--model linear``: bounded endpoint-logit depth-dependent dispersion
  :math:`\rho(N) = \operatorname{expit}(d_1 + d_2 (N - \text{center}) / \text{scale})`.
- ``--groupby <col>``: for RNA-seq GTF counts, aggregate features by a parent
  column (such as ``gene_id`` or ``transcript_id``) prior to testing.
- ``--per-variant``: test each variant independently instead of aggregating by
  region.

Unified SNV + Indel Workflow (``--variants joint``)
---------------------------------------------------

To analyze both SNVs and 1–20 bp indels in a single pass without linear-CIGAR
mapping bias, run ``--variants joint`` (or ``--variants indel`` for indels
only). In paired-end mode with original FASTQs, ``make-reads`` uses the
``twin5p`` counterfactual constructor and enables the phasing-free
``focal-patch-v2`` capture supplement by default to rescue reads missed or
soft-clipped at 6–20 bp insertions during initial alignment.

Step 1 — Counterfactual read generation, remapping, and certification
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: bash

   # Step 1a: generate joint SNV + 1-20 bp indel counterfactual FASTQs
   # (defaults: --indel-constructor twin5p, --indel-capture-supplement focal-patch-v2,
   #  --indel-background-policy marginalized, --max-indel-len 20)
   wasp2-map make-reads \
     sample.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --variants joint \
     --reference genome.fa \
     --fastq-r1 reads_r1.fq.gz \
     --fastq-r2 reads_r2.fq.gz \
     --out_dir wasp_joint \
     --threads 4

   # Step 1b: remap with the SAME aligner and parameters used originally
   bwa mem -M -t 8 genome.fa \
     wasp_joint/sample_swapped_alleles_r1.fq \
     wasp_joint/sample_swapped_alleles_r2.fq \
     | samtools sort -@ 4 -o wasp_joint/sample_remapped.bam -
   samtools index wasp_joint/sample_remapped.bam

   # Step 1c: certify fragments in Rust and write provenance-stamped BAM
   # If genome.fa.alt sits next to genome.fa, GRCh38 .alt projection is auto-discovered.
   # You may also pass --alt-file /path/to/genome.fa.alt explicitly.
   wasp2-map filter-remapped \
     wasp_joint/sample_remapped.bam \
     --wasp_data_json wasp_joint/sample_wasp_data_files.json \
     --out_bam wasp_joint/sample_joint_filtered.bam \
     --threads 4

.. note::

   - **GRCh38 ALT auto-discovery**: when ``<reference>.alt`` is present
     next to ``--reference``, ``filter-remapped`` automatically activates the
     strict fail-closed ALT-contig projection guard (requiring exact ±25 bp
     oriented ``A/C/G/T`` identity on a single contiguous ungapped primary
     block while always preserving repeat-completion competitors). Pass
     ``--alt-file`` if your ``.alt`` file lives at another path.
   - **BAM-only fallback**: if original paired FASTQs are unavailable, replace
     ``--fastq-r1`` / ``--fastq-r2`` with ``--bam-unclipped-fallback``
     (``focal-patch-v2`` is disabled automatically in fallback or single-end
     mode; hard-clipped indel templates fail closed).
   - **Provenance preservation**: ``sample_joint_filtered.bam`` carries an
     embedded ``@CO wasp2_combinatorics_provenance:...`` header and
     ``WI``/``WA``/``WC``/``WP``/``WS`` SAM tags on original records. Do not
     strip BAM headers or custom tags before counting.

Step 2 — Joint allele counting
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: bash

   wasp2-count count-variants \
     wasp_joint/sample_joint_filtered.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --variants joint \
     --reference genome.fa \
     --region peaks.bed \
     --out_file joint_counts.tsv

``count-variants`` validates the BAM provenance header against ``genome.fa``
and ``variants.vcf.gz`` SHA-256 digests and applies ``--dedup-scope auto``
(which selects ``per-region`` whenever ``--region`` is supplied so each
original fragment contributes at most one count per peak/gene across
co-occurring SNVs and indels).

Step 3 — Joint allelic imbalance testing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Both ``--model single`` and ``--model linear`` work directly on
``joint_counts.tsv`` (co-localized SNV and indel records at the same genomic
position are preserved distinctly by ``(ref, alt)`` during deduplication):

.. code-block:: bash

   # Global single dispersion (default NumericPolicy::Auto centered -> wide fallback)
   wasp2-analyze find-imbalance \
     joint_counts.tsv \
     --min 10 \
     --pseudocount 1 \
     --model single \
     --phased \
     --out_file joint_ai_single.tsv

   # Bounded endpoint-logit depth-dependent dispersion
   wasp2-analyze find-imbalance \
     joint_counts.tsv \
     --min 10 \
     --pseudocount 1 \
     --model linear \
     --phased \
     --out_file joint_ai_linear.tsv

Filtering and Interpretation
----------------------------

Output columns for bulk ``find-imbalance`` include ``region``, ``ref_count``,
``alt_count``, ``N``, ``snp_count``, ``null_ll``, ``alt_ll``, ``mu``, ``lrt``,
``pval``, and ``fdr_pval``. Cohort runs add donor and provenance artifacts.

.. code-block:: python

   import pandas as pd

   results = pd.read_csv("ai_results_single.tsv", sep="\t")  # or "joint_ai_single.tsv"
   significant = results.loc[results["fdr_pval"] < 0.05]
   significant.to_csv("significant_ai.tsv", sep="\t", index=False)

``mu`` is a fitted proportion in the model's regional orientation. In the
unphased model, the first variant anchors that orientation and subsequent
variants are averaged over possible orientations; phased orientation depends on
the selected donor genotypes. Regional ``mu`` does not directly identify the
``REF`` or ``ALT`` allele of every constituent variant.

Inspect coverage, genotypes, mapping-filter audit metrics, and copy-number
changes before drawing biological conclusions. Integrating eQTL or caQTL
results requires matching variant identities and explicitly harmonizing effect
alleles and haplotypes; the sign of ``mu - 0.5`` alone does not establish
effect concordance.

Troubleshooting
---------------

**Few variants found.** Confirm the VCF sample column matches ``--samples``,
the VCF contains heterozygous genotypes for this donor, chromosome naming
(``chr1`` vs. ``1``) matches between BAM, VCF, FASTA, and region BED/GTF, and
the files share the same reference build.

**Provenance validation error in joint counting.** Verify that
``--reference``, ``variants.vcf.gz``, ``--samples``, and ``--variants`` match
the exact files used in ``wasp2-map make-reads`` and ``filter-remapped``.

**Phased flag rejected during analysis.** ``--phased`` requires ``0|1`` or
``1|0`` at every retained observation. Omit ``--phased`` to run the unphased
model on mixed or unphased genotypes.

**Low power / few significant results.** Increase sequencing depth, inspect
filter rates in the mapping audit JSON, lower ``--min`` cautiously, or
aggregate at a coarser region level (for example, gene level via
``--groupby``).

**Too many significant results.** Confirm WASP mapping bias correction was
applied with the exact original aligner and parameters, inspect for CNVs or
batch effects, and verify FDR thresholds.

See Also
--------

- :doc:`/methods/mapping_filter` — WASP2 algorithm architecture, indel
  combinatorics, ``.alt`` projection guard, and statistical models
- :doc:`/user_guide/mapping` — full mapping CLI reference
- :doc:`/user_guide/counting` — bulk and cohort counting CLI reference
- :doc:`/user_guide/analysis` — analysis CLI reference, donor-local scope, and defaults
- :doc:`/tutorials/single_cell_workflow` — single-cell workflow tutorial
