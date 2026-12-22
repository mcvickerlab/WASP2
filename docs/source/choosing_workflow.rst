Choosing the Right Workflow
===========================

WASP2 supports bulk SNV, bulk indel and joint SNV+indel, locked multi-donor
cohort, and barcode-based single-cell ATAC-seq workflows. Use this guide to
select the right commands and statistical model for your experiment.

.. list-table::
   :header-rows: 1
   :widths: 22 24 28 26

   * - Workflow
     - Inputs
     - Core CLI Path
     - Start Here
   * - **Bulk SNV (RNA-seq / ATAC-seq)**
     - BAM + donor VCF + GTF/GFF3 or BED
     - ``wasp2-map`` (default ``--variants snv``) -> ``wasp2-count count-variants`` -> ``wasp2-analyze find-imbalance``
     - :doc:`tutorials/bulk_workflow`
   * - **Bulk Indel / Joint SNV+Indel (1–20 bp)**
     - BAM + indexed FASTA + donor VCF (+ raw R1/R2 FASTQs for paired-end mapping)
     - ``wasp2-map`` / ``wasp2-count count-variants`` with ``--variants indel`` or ``--variants joint`` -> ``wasp2-analyze find-imbalance``
     - :doc:`user_guide/mapping`, :doc:`user_guide/counting`
   * - **Multi-Donor Bulk Cohort**
     - Donor manifest TSV + indexed cohort VCF + per-donor BAMs
     - ``wasp2-count count-cohort --unit snv|feature`` -> ``wasp2-analyze find-imbalance --scope per-donor --unit snv|feature``
     - :doc:`user_guide/counting`, :doc:`user_guide/analysis`
   * - **Single-Cell ATAC-seq (10x / CB-tagged)**
     - ``CB``-tagged BAM + donor VCF + barcode whitelist (+ BED/peak features)
     - ``wasp2-count count-variants-sc`` -> ``wasp2-analyze find-imbalance-sc`` / ``compare-imbalance``
     - :doc:`tutorials/single_cell_workflow`, :doc:`user_guide/single_cell`
   * - **Single-Cell RNA-seq**
     - ``CB``-tagged BAM + UMI tags
     - Not natively UMI-deduplicated; deduplicate UMIs upstream or aggregate to pseudobulk before bulk workflows
     - :doc:`user_guide/single_cell`

Decision Flowchart
------------------

**Step 1: What sequencing assay did you run?**

* Bulk RNA-seq or bulk ATAC-seq -> go to Step 2
* Single-cell ATAC-seq (``CB``-tagged BAM) -> go to Step 4
* Single-cell RNA-seq -> ``wasp2-count count-variants-sc`` does not perform
  UMI-aware molecule deduplication. The validated single-cell workflow is
  scATAC-seq; for scRNA-seq, deduplicate UMIs upstream or collapse to
  pseudobulk BAMs before running bulk workflows.

**Step 2: Single donor or multi-donor cohort?**

* Single donor (or pooled multi-sample count table) -> go to Step 3
* Multi-donor cohort with one final WASP-filtered BAM per donor -> use
  ``wasp2-count count-cohort`` with a three-column manifest
  (``donor_id``, ``vcf_sample``, ``bam``), followed by
  ``wasp2-analyze find-imbalance --scope per-donor --unit snv|feature``.
  See :doc:`user_guide/counting` and :doc:`user_guide/analysis`.

**Step 3: SNVs only, or indels / joint SNV+indel (up to 20 bp)?**

* SNVs only -> use the default ``--variants snv`` mode across ``wasp2-map``
  and ``wasp2-count count-variants``. Use GTF/GFF3 with ``--region`` for bulk
  RNA-seq genes or BED/MACS2 peak files for bulk ATAC-seq peaks. See
  :doc:`tutorials/bulk_workflow`.
* Indels (1–20 bp) or joint SNV+indel -> pass ``--variants indel`` or
  ``--variants joint`` with an indexed reference FASTA (``--reference``).
  For bias-corrected mapping, supply original paired FASTQs
  (``--fastq-r1`` / ``--fastq-r2``) so ``wasp2-map make-reads`` uses the
  default ``focal-patch-v2`` capture supplement. Note that
  ``wasp2-map --variants joint`` (and certified joint counting) requires phased
  heterozygous SNVs (``0|1`` / ``1|0``) for the selected donor; for unphased
  VCFs, phase first or run ``--variants snv`` and ``--variants indel``
  separately (direct ordinary-BAM ``wasp2-count --variants joint`` accepts
  unphased VCFs). See :doc:`user_guide/mapping` and
  :doc:`user_guide/counting`.

**Step 4: Single-cell ATAC-seq analysis**

* Count per-cell alleles with ``wasp2-count count-variants-sc`` (supports
  ``--variants snv``, ``indel``, or ``joint``; accepts BED or MACS2 peak
  files via ``--feature`` / ``--region``).
* Test allelic imbalance within each cell group with
  ``wasp2-analyze find-imbalance-sc``, and test differential imbalance between
  groups with ``wasp2-analyze compare-imbalance``. See
  :doc:`user_guide/single_cell`.

Choosing a Dispersion Model (``--model single`` vs. ``--model linear``)
-----------------------------------------------------------------------

``wasp2-analyze find-imbalance`` supports two beta-binomial dispersion models:

.. list-table::
   :header-rows: 1
   :widths: 18 42 40

   * - Model
     - Statistical Behavior
     - When to Choose
   * - ``--model single`` (default)
     - Fits one global scalar overdispersion parameter :math:`\rho \in (0, 1)`
       across all retained sites. Uses automatic centered arithmetic by default
       (when all retained regions have positive adjusted counts and total
       adjusted depth :math:`\le 65{,}535`), seamlessly falling back to wide
       ``f64`` arithmetic otherwise.
     - Recommended default for most bulk RNA-seq, bulk ATAC-seq, per-donor,
       and single-cell workflows. Fast, numerically stable, and directly
       comparable across studies.
   * - ``--model linear``
     - Models :math:`\rho(N)` as a logistic function of sequencing depth
       :math:`N` using the bounded endpoint-logit optimizer (enabled by default
       in v1.5.0 Rust builds). Automatically uses wide ``f64`` arithmetic
       (cannot be combined with explicit ``--numeric-policy centered``).
     - Appropriate for genome-wide variable-depth libraries (such as ATAC-seq
       or ChIP-seq with a wide sequencing-depth dynamic range) where
       overdispersion varies systematically with depth. Avoid on small target
       panels or narrow/constant-depth datasets where the extra depth-slope
       parameter :math:`d_2` can overfit — prefer ``--model single`` there.

For multi-donor cohorts with ``--scope per-donor``, you can pair either model
with:

* ``--dispersion-scope per-donor`` (default): fits dispersion independently for
  each included donor, capturing donor-specific technical variation.
* ``--dispersion-scope global``: fits one shared dispersion payload across all
  eligible donor observations and reuses it identically across donors, useful
  when individual donors have modest site counts.

See :doc:`user_guide/analysis` for full numeric-policy rules, provenance
artifacts, and opt-in experimental calibration modes.

Do I Need to Run the WASP Remapping Step?
-----------------------------------------

The remapping step (``wasp2-map``) corrects **reference mapping bias** — reads
carrying the alternate allele are harder to map than reference-allele reads,
causing false-positive imbalance signals.

**You need remapping if:**

* Your BAM was aligned with a standard aligner (BWA-MEM, STAR, HISAT2, bowtie2)
* You want rigorous bias-controlled SNV, indel, or joint allele-specific
  analysis
* You are studying regions with dense variation, repeats, or indels

**You can skip remapping if:**

* Your BAM was already produced by a bias-corrected pipeline
* You are running quick exploratory direct counting (``wasp2-count`` supports
  direct SNV, indel, and joint counting on ordinary indexed BAMs, with an
  explicit warning that mapping bias is not corrected)
* You are using simulated or controlled benchmarks

See :doc:`user_guide/mapping` for the full remapping workflow.

What VCF Do I Need?
-------------------

WASP2 uses heterozygous variants for the selected donor sample(s). Supported
formats are:

* VCF / bgzipped VCF (``.vcf.gz`` + tabix index) / BCF (indexed for cohort and
  direct indel/joint counting)
* PLINK2 PGEN files (with ``.pvar`` + ``.psam``) for SNV mapping and counting

Phasing is optional in default SNV and indel modes, with one important
exception for joint remapping:

* **Joint remapping (``wasp2-map --variants joint`` and certified joint
  counting)** requires phased heterozygous SNVs (``0|1`` or ``1|0``) for the
  selected donor (failing closed with exit code 2 on unphased ``0/1``/``1/0``
  SNVs). If your VCF is unphased, phase it first or run ``--variants snv`` and
  ``--variants indel`` separately. Direct ordinary-BAM
  ``wasp2-count --variants joint`` accepts unphased VCFs.
* Bulk ``find-imbalance`` ignores phase by default; passing ``--phased``
  strictly validates that every retained observation carries ``0|1`` or
  ``1|0`` (failing closed otherwise).
* Single-cell ``find-imbalance-sc`` and ``compare-imbalance`` automatically
  use phased inference when all retained heterozygotes for the selected sample
  are phased (``0|1`` or ``1|0``, even a single orientation) and fall back to
  unphased with a warning on mixed calls. Pass ``--phased`` to fail closed on
  unphased calls, or ``--unphased`` to always ignore phase.
* For direct indel or joint counting on a restricted target panel, supply a
  full indexed donor VCF via ``--background-vcf`` so neighboring variants and
  homozygous alternate alleles are modeled accurately.

See :doc:`user_guide/counting` and :doc:`user_guide/analysis` for details.

Nextflow Pipelines
------------------

If you prefer a managed workflow with automatic parallelization,
containerization, and output publishing, use the bundled Nextflow pipelines in
`pipelines/ <https://github.com/mcvickerlab/WASP2/tree/master/pipelines>`_
instead of invoking each CLI step manually:

* `nf-rnaseq <https://github.com/mcvickerlab/WASP2/tree/master/pipelines/nf-rnaseq>`_
  — bulk RNA-seq allele-specific expression
* `nf-atacseq <https://github.com/mcvickerlab/WASP2/tree/master/pipelines/nf-atacseq>`_
  — bulk ATAC-seq allele-specific chromatin accessibility
* `nf-scatac <https://github.com/mcvickerlab/WASP2/tree/master/pipelines/nf-scatac>`_
  — scATAC coverage workflow; see its documentation for current BAM and
  inference requirements
* `nf-outrider <https://github.com/mcvickerlab/WASP2/tree/master/pipelines/nf-outrider>`_
  — outlier expression detection with allele-aware correction

See the `pipelines README <https://github.com/mcvickerlab/WASP2/blob/master/pipelines/README.md>`_
and each pipeline's documentation for samplesheet formats and parameter
references.
