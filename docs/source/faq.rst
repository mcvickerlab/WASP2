Frequently Asked Questions
==========================

Installation
------------

**Which install method should I use?**

For most users: ``mamba install -c conda-forge -c bioconda wasp2`` (Bioconda).
This installs WASP2 and all dependencies (samtools, bcftools, bedtools) in one step.

Use ``pip install wasp2`` if you are on a system without conda or want a specific
Python environment. You will need to install samtools, bcftools, and bedtools separately.

Use Docker or Singularity on HPC clusters or when you need full reproducibility.

**What Python versions are supported?**

The development branch tests Python 3.10, 3.11, 3.12, and 3.13. Available
published wheels depend on the release and platform; see the release files.

**Why do I get an error about missing samtools/bcftools/bedtools?**

The PyPI wheel bundles the Rust extension and htslib but not the system binaries.
Install them via conda (``mamba install -c bioconda samtools bcftools bedtools``)
or your system package manager.

**How do I run WASP2 on older non-AVX2 HPC nodes, Apple Silicon, or HPC Apptainer/Singularity?**

* **Older x86-64 HPC nodes (no AVX2/BMI2):** Standard ``polars`` wheels can fail
  with ``Illegal instruction (SIGILL)`` on older compute nodes (such as Intel
  Ivy Bridge SGE nodes). Replace the AVX2 ``polars`` wheel with
  ``polars-lts-cpu`` using:
  ``pip install "wasp2[legacy-cpu]" && pip uninstall -y polars && pip install --force-reinstall --no-deps "polars-lts-cpu>=1.0.0,<2.0"``,
  and avoid ``RUSTFLAGS="-C target-cpu=native"`` when building from source for
  heterogeneous clusters. From a WASP2 source checkout, you can verify
  compatibility on compute nodes with
  ``python3 scripts/check_cpu_and_polars_compat.py``.
* **Apple Silicon (arm64):** Native macOS 11+ ``arm64`` PyPI wheels,
  Bioconda/Pixi ``osx-arm64`` builds, and ``linux/arm64`` Docker images are
  provided; no Rosetta emulation is required.
* **HPC clusters without Docker:** Pull or build a SIF image with Apptainer or
  Singularity (``apptainer pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG``
  or download the release ``wasp2_<VERSION>.sif`` artifact) and bind-mount data
  directories with ``--bind "$PWD":/data``. See :doc:`installation` for details.

Input Data
----------

**Do I need phased genotypes?**

No. Counting uses bases at heterozygous variant positions and does not require
phasing. Bulk analysis supports phased and unphased likelihoods; select
``--phased`` only when using suitable phased genotypes. Single-cell analysis
checks genotypes automatically unless explicitly set to ``--unphased``.

**What VCF formats does WASP2 support?**

* VCF or BCF (bgzip-compressed + tabix-indexed: ``.vcf.gz`` + ``.tbi``)
* PLINK2 PGEN format (``.pgen`` + ``.pvar`` + ``.psam``)

Multi-sample VCFs are supported; use ``-s SAMPLE_ID`` to specify the target sample.

**Can I use an unphased VCF?**

Yes for SNV remapping/counting (``--variants snv``), indel-only remapping/counting
(``--variants indel``), and direct ordinary-BAM joint counting
(``wasp2-count --variants joint`` on an uncertified BAM). However,
``wasp2-map make-reads --variants joint`` (and certified joint counting) requires
phased heterozygous SNVs (``0|1`` or ``1|0``) for the selected donor and fails
closed on unphased heterozygous SNVs; for unphased VCFs, phase the VCF first or
run ``--variants snv`` and ``--variants indel`` separately. During analysis, omit
``--phased`` when haplotype phase is unavailable so the unphased model
marginalizes possible orientations rather than treating arbitrary assignments as
known phase.

**My BAM doesn't have read groups. Will WASP2 work?**

Yes, for counting. Read groups are not required for allele counting. For the
remapping step (``wasp2-map``), the sample ID is needed to look up variants in
a multi-sample VCF — pass it explicitly with ``-s SAMPLE_ID``.

Running WASP2
-------------

**How long does each step take?**

Typical runtimes on a single core for a 30× whole-genome BAM (~100M reads):

* ``wasp2-map make-reads``: 2–4 hours
* Re-alignment (external): depends on aligner
* ``wasp2-map filter-remapped``: 1–2 hours
* ``wasp2-count count-variants``: 30–60 minutes
* ``wasp2-analyze find-imbalance``: < 5 minutes

Use the Nextflow pipelines for automatic parallelization across chromosomes/samples.

**Can I run WASP2 on multiple samples at once?**

Yes. For multi-donor bulk cohorts with one final WASP-filtered BAM per donor,
use ``wasp2-count count-cohort`` (with a three-column ``donor_id`` /
``vcf_sample`` / ``bam`` manifest) to produce a locked cohort bundle, then run
``wasp2-analyze find-imbalance --scope per-donor --unit snv|feature`` for
donor-local inference and FDR correction. For parallelizing upstream mapping
across many samples, run jobs on a cluster scheduler (SLURM, PBS, SGE) or use
the bundled Nextflow pipelines. See :doc:`user_guide/counting` and
:doc:`user_guide/analysis`.

**What is the --region flag for?**

Supply a region **file**, such as ``peaks.bed`` or ``genes.gtf``, to restrict
and annotate overlapping variants. ``--region`` is not a ``chr:start-end``
interval string. Single-cell region input uses BED peaks.

**How does paired-end indel remapping work by default (focal-patch-v2), and how do I change or disable it?**

In ``v1.5.0``, ``wasp2-map make-reads`` with ``--variants indel`` or
``--variants joint`` and paired-end original FASTQs (``--fastq-r1`` and
``--fastq-r2``) defaults to ``--indel-capture-supplement focal-patch-v2`` to
rescue missed or soft-clipped paired-end reads at indels without introducing
phase-switch bias. For single-end inputs or ``--bam-unclipped-fallback``, the
capture supplement is disabled automatically when omitted (passing a supplement
explicitly with incompatible inputs fails closed).

To disable rescue or select the earlier supplement explicitly, pass:

.. code-block:: bash

   # Disable capture supplement
   wasp2-map make-reads ... --variants joint --indel-capture-supplement none

   # Explicitly select focal-patch (optional --bwa-bin /path/to/bwa)
   wasp2-map make-reads ... --variants joint --indel-capture-supplement focal-patch

**How does WASP2 handle GRCh38 ALT contigs during indel filtering?**

When running ``wasp2-map filter-remapped`` on ``--variants indel`` or
``--variants joint`` bundles aligned to a GRCh38 reference with ALT haplotype
contigs (``*_alt``), WASP2 automatically discovers ``<reference>.alt`` beside
the reference FASTA (including symlink-sibling layouts), or uses an explicit
``--alt-file <genome.fa.alt>``. Passing ``--alt-file`` on SNV bundles,
positional SNV BAMs, or missing/unreadable paths fails closed with exit code 2.

The projection guard is strict and fail-closed: a BAM competitor set is exempted
only when **every** listed BAM competitor for that record/window is an ``*_alt``
contig with a single unambiguous primary SAM alignment (``flag`` 0 or 16) in the
``.alt`` file, a contiguous ungapped alignment block (``M``/``=``) covering the
focal allele plus at least ``±25 bp`` flanks on both sides, and exact canonical
``A/C/G/T`` sequence identity to the primary chromosome. Non-ALT competitors and
repeat-completion competitors are never exempted. If ``<reference>.alt`` is
absent and ``--alt-file`` is omitted, the guard acts as a clean no-op.

**How does WASP2 handle RNA splice gaps (CIGAR N) during indel/joint mapping?**

During ``--variants indel`` and ``--variants joint`` mapping, spliced RNA reads
containing ``CIGAR N`` intron skips (e.g., from STAR) are evaluated strictly on
their aligned exon blocks, never across skipped intron intervals:

* Spliced fragments whose intron spans an intronic indel (while neither mate's
  aligned exon blocks overlap a focal indel) are released untouched to
  ``keep.bam`` (and in ``joint`` mode, exonic SNV-only overlaps still proceed
  through SNV remapping).
* Spliced fragments where an aligned exon block directly overlaps a focal indel
  are excluded fail-closed (recorded as
  ``excluded:spliced_n_cigar_overlapping_indel``) rather than constructing
  invalid linear genomic flank swaps across splice junctions.

Single-Cell
-----------

**What single-cell chemistries are supported?**

The validated workflow is scATAC-seq with a barcode-tagged BAM. The current
counter does not implement UMI-aware molecule counting for scRNA-seq.
See :doc:`user_guide/single_cell` for barcode files and supported outputs.

**Do I need Cell Ranger output?**

No. Counting requires a sorted, indexed BAM with cell barcodes in a tag
(default ``CB``), donor variants, and a one-column barcode whitelist.
Analysis uses a separate two-column barcode-to-group mapping. Fragment
coordinates alone cannot provide REF/ALT base evidence.

**How do I get per-cell-type results?**

Run ``wasp2-count count-variants-sc`` on your ``CB``-tagged BAM with a
one-column barcode whitelist to generate an ``.h5ad`` count matrix, then pass
that ``.h5ad`` together with a two-column barcode-to-cell-type mapping TSV to
``wasp2-analyze find-imbalance-sc`` for native per-cell-type allelic imbalance
testing or ``wasp2-analyze compare-imbalance`` for differential allelic
imbalance between cell types. See :doc:`user_guide/single_cell` and
:doc:`tutorials/single_cell_workflow`.

Output and Results
------------------

**What does the p-value in the output represent?**

The p-value comes from a likelihood ratio test comparing the beta-binomial model
under allelic imbalance vs. the null model of balanced expression. The model
estimates overdispersion from the supplied counts.

**What are the default statistical dispersion and numerical arithmetic policies in v1.5.0?**

* **Default dispersion model (--model single):** ``wasp2-analyze find-imbalance``
  defaults to ``--model single`` using centered arithmetic
  (``--numeric-policy centered``) with **automatic fallback** to wide ``f64``
  (``Wide``) arithmetic whenever centered arithmetic is inapplicable (linear
  dispersion, adjusted depth ``> 65,535``, non-positive adjusted counts, capture
  offsets, or ``--experimental-context-calibration``). Explicitly passing
  ``--numeric-policy centered`` fails closed on incompatible options or data.
* **Linear dispersion model (--model linear):** Uses the bounded
  endpoint-logit optimizer (the ``research-linear`` Cargo feature, enabled by
  default in ``v1.5.0`` builds; verify with
  ``python -c "import wasp2_rust; print(wasp2_rust.research_linear_enabled())"``).
  Bounding logits at the observed depth endpoints (``[-10, 10]``) keeps the
  fitted dispersion curve well-behaved across depth without clipping at
  prediction time. ``--model single`` remains the recommended default; use
  ``--model linear`` on genome-wide variable-depth libraries (such as ATAC-seq
  or ChIP-seq with wide sequencing-depth dynamic range), and prefer
  ``--model single`` on small target panels or narrow/constant-depth datasets
  where the extra depth-slope parameter ``d2`` can overfit.
* **Legacy archive replay:** To reproduce pre-1.5.0 archived CSV arithmetic on
  ``find-imbalance`` or ``compare-imbalance``, pass
  ``--numeric-policy original-csv``.

**What FDR threshold should I use?**

The standard threshold is FDR < 0.05. For discovery analyses you may want
FDR < 0.1. For validation or follow-up experiments, consider FDR < 0.01.
See :doc:`user_guide/analysis` for the Benjamini–Hochberg FDR procedure and
statistical contracts.

**My output has very few significant sites. What's wrong?**

Common causes:

* Low coverage at heterozygous sites (inspect depth and the minimum-count threshold)
* Too few heterozygous variants in the VCF
* VCF and BAM use different chromosome naming conventions (``chr1`` vs ``1``)

**My output has too many significant sites (inflated FDR).**

This typically means mapping bias is driving the signal. Run the WASP remapping
step (``wasp2-map``) before counting. See :doc:`user_guide/mapping`.

**For ATAC-seq, do I need to use WASP-remapped BAMs?**

Yes. WASP2 counting applies primary-only alignment filtering
(``!unmapped && !secondary && !supplementary``, SAM flag ``0x904``) — with
assay-specific duplicate/QC rules (bulk SNVs admit duplicate-marked records
``0x400``, single-cell SNVs exclude duplicates ``0x400``, and direct indel
counting excludes duplicates ``0x400`` and QC-fail ``0x200``) — but it does
**not** correct reference mapping bias on its own (see
:doc:`methods/mapping_filter`). You must run ``wasp2-map make-reads`` +
re-alignment + ``wasp2-map filter-remapped`` first, then pass the resulting
final filtered BAM to ``wasp2-count``. Counting on raw BWA output
leaves reference bias uncorrected — reads carrying the alt allele are
systematically under-represented.

The same requirement applies to RNA-seq and scATAC-seq. The only difference
is the aligner used in the re-alignment step (STAR for RNA, BWA for ATAC).

Troubleshooting
---------------

**I get "chromosome not found" errors.**

VCF and BAM must use the same chromosome naming convention. If your VCF uses
``chr1`` and your BAM uses ``1`` (or vice versa), use ``bcftools annotate --rename-chrs``
to harmonize the VCF.

**The Rust extension fails to load.**

This happens if the wheel was built for a different platform or Python version.
Try reinstalling: ``pip install --force-reinstall wasp2``. If building from source,
run ``pixi run build`` to rebuild, then ``pixi run verify`` to check it.

**WASP2 runs but produces an empty counts file.**

Check that:

* The BAM is coordinate-sorted and indexed (``.bai`` file present)
* The VCF overlaps the regions in your BAM
* The sample name passed with ``-s`` matches a sample in the VCF

Use ``bcftools query -l variants.vcf.gz`` to list VCF sample names.
