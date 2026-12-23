Mapping Module
==============

Overview
--------

``wasp2-map`` implements the WASP remap-and-filter workflow for removing
reference mapping bias before allele counting. It supports SNV-only remapping
(default), indel-only remapping (1–20 bp), and joint SNV+indel remapping via
``--variants {snv|indel|joint}``.

The public CLI provides two commands:

1. ``make-reads``: identify reads overlapping eligible sample variants and
   generate allele-swapped FASTQ files (and a provenance bundle JSON) for
   remapping.
2. ``filter-remapped``: evaluate remapped alignments against the original
   loci (and competing decoy/repeat placements for indel/joint modes) and
   write the bias-filtered BAM.

There is no separate ``find-intersecting-snps`` command in WASP2; overlap
detection is built directly into ``make-reads``.

SNV Workflow (Default: ``--variants snv``)
------------------------------------------

Step 1: Generate swapped reads
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   wasp2-map make-reads \
     sample.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --out_dir wasp_output

This writes:

* ``sample_to_remap.bam``: original reads overlapping eligible variants
* ``sample_keep.bam``: reads that never overlapped eligible variants
* ``sample_swapped_alleles_r1.fq`` and ``sample_swapped_alleles_r2.fq``
  (or ``sample_swapped_alleles.fq`` for single-end): swapped FASTQ reads to
  realign
* ``sample_wasp_data_files.json``: metadata and phase telemetry for
  ``filter-remapped``

Step 2: Realign swapped reads
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Realign using the same aligner and alignment parameters used to produce the
original BAM:

.. code-block:: bash

   bwa mem -M -t 8 genome.fa \
     wasp_output/sample_swapped_alleles_r1.fq \
     wasp_output/sample_swapped_alleles_r2.fq | \
     samtools sort -o wasp_output/sample_remapped.bam -

   samtools index wasp_output/sample_remapped.bam

Step 3: Filter remapped reads
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   wasp2-map filter-remapped \
     wasp_output/sample_remapped.bam \
     --wasp-data-json wasp_output/sample_wasp_data_files.json \
     --out_bam wasp_output/sample_wasp_filtered.bam

In SNV mode, you can alternatively pass ``to_remap_bam`` and ``keep_bam``
positionally instead of ``--wasp-data-json`` / ``--wasp_data_json``.

Indel and Joint Mapping (``--variants indel|joint``)
----------------------------------------------------

WASP2 v1.5.0 provides combinatorics-based allele swapping and competitor-aware
filtering for biallelic indels up to 20 bp (``--variants indel``) or combined
SNVs and indels (``--variants joint``).

Requirements and typical invocation:

* An indexed reference FASTA (``--reference genome.fa`` with ``genome.fa.fai``)
  is required.
* Original raw FASTQ files (``--fastq-r1`` and, for paired-end libraries,
  ``--fastq-r2``) are strongly recommended so clipped or unmapped mate
  templates can be reconstructed and rescued cleanly.
* When original FASTQs are unavailable, pass ``--bam-unclipped-fallback`` to
  reconstruct unclipped templates directly from the BAM (hard-clipped or
  missing-mate indel templates fail closed).
* **Phased heterozygous SNVs required for ``--variants joint``**: in
  ``wasp2-map make-reads --variants joint`` (and downstream certified joint
  counting), every unmasked biallelic heterozygous SNV for the selected donor
  must be phased (``0|1`` or ``1|0``); unphased heterozygous SNVs (``0/1`` or
  ``1/0``) fail closed with exit code **2**. If your VCF is unphased, phase it
  first or run ``--variants snv`` and ``--variants indel`` separately. (Direct
  counting on ordinary uncertified BAMs with ``wasp2-count --variants joint``
  accepts unphased VCFs.)

.. code-block:: bash

   # Step 1: Generate SNV + indel swapped FASTQs (paired-end; uses focal-patch-v2 by default)
   wasp2-map make-reads \
     sample.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --variants joint \
     --reference genome.fa \
     --fastq-r1 sample_R1.fq.gz \
     --fastq-r2 sample_R2.fq.gz \
     --out_dir wasp_joint

   # Step 2: Realign swapped reads with the same aligner settings
   bwa mem -M -t 8 genome.fa \
     wasp_joint/sample_swapped_alleles_r1.fq \
     wasp_joint/sample_swapped_alleles_r2.fq | \
     samtools sort -o wasp_joint/sample_remapped.bam -

   samtools index wasp_joint/sample_remapped.bam

   # Step 3: Filter remapped reads using the Step 1 bundle JSON
   wasp2-map filter-remapped \
     wasp_joint/sample_remapped.bam \
     --wasp-data-json wasp_joint/sample_wasp_data_files.json \
     --out_bam wasp_joint/sample_wasp_filtered.bam

``focal-patch-v2`` Capture Supplement (v1.5.0 Default)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Standard aligners frequently soft-clip or fail to map reads carrying alternate
indel alleles in the initial alignment, creating an asymmetric capture deficit
before remapping even begins.

In v1.5.0, ``--indel-capture-supplement`` defaults to ``focal-patch-v2`` for
paired-end FASTQ runs under ``--variants indel`` and ``--variants joint``:

* ``focal-patch-v2`` (default for paired FASTQs): builds an in-memory syncmer
  patch index over focal indel windows and rescues missed or clipped
  paired-end reads directly from ``--fastq-r1`` / ``--fastq-r2`` without
  spawning an external ``bwa`` subprocess.
* ``focal-patch``: uses an external ``bwa`` alignment pass to rescue missed
  indel reads (accepts ``--bwa-bin`` if ``bwa`` is not on ``PATH``).
* ``none``: disables capture-supplement rescue and relies only on reads
  already captured in the input BAM.

When ``--indel-capture-supplement`` is omitted on single-end runs or
``--bam-unclipped-fallback`` runs, the capture supplement is disabled
automatically. Explicitly requesting ``focal-patch`` or ``focal-patch-v2``
with incompatible inputs (such as single-end or BAM-only fallback) fails
closed with exit code 2.

Twin5p Phase-Aware Allele Swapping and Constructors
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``--indel-constructor`` option controls how counterfactual allele
sequences are reconstructed around indels:

* ``twin5p`` (default): anchors each mate at its 5' end and preserves full
  read length by extending or trimming the 3' end using the donor haplotype
  reference context. Extension bases receive Phred quality ``--insert-qual``
  (default **20** in ``indel`` / ``joint`` mode, **30** in ``snv`` mode).
  ``twin5p`` preserves phase-switch invariance across phased haplotypes.
* ``shared-footprint``: trims reconstructed reads to the shared sequence span
  across alleles.

Use ``--indel-background-policy`` (default ``marginalized``; alternatives
``robust-agreement`` and ``maximized``) to control how counterfactual evidence
is combined across uncertain neighboring heterozygous backgrounds. Both
``--indel-constructor`` and ``--indel-background-policy`` are recorded in the
Step 1 metadata JSON: during ``filter-remapped``, ``--indel-constructor``
verifies that the constructor matches Step 1 (failing closed on mismatch),
whereas ``--indel-background-policy`` can override the background policy.

Bounded Streaming Performance
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In v1.5.0, combinatorics indel preparation uses an indexed prefix-max bisect
sweep-line for VCF cluster windowing rather than a quadratic scan, preserving
identical cluster window bounds and site membership across dense variant
regions. During ``focal-patch-v2`` rescue, uncaptured FASTQ read pairs are
streamed into the Rust ``CsrSyncmerPatchIndex`` matcher in bounded
262,144-pair chunks while releasing the Python GIL, keeping peak memory
bounded while producing byte-identical rescue candidates across chunk sizes.

Strict Fail-Closed GRCh38 ``.alt``-Contig Projection Guard
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

GRCh38 references that include alternate haplotype scaffolds (``*_alt``
contigs) alongside a companion ``<reference>.alt`` SAM file can report
alternate-contig alignments for reads that legitimately belong to the primary
focal locus. Without projection awareness, those ``*_alt`` hits can appear as
spurious competing decoy placements during ``filter-remapped``.

``wasp2-map filter-remapped`` provides a strict, fail-closed ``.alt``-contig
projection guard via ``--alt-file``:

.. code-block:: bash

   wasp2-map filter-remapped \
     wasp_joint/sample_remapped.bam \
     --wasp-data-json wasp_joint/sample_wasp_data_files.json \
     --alt-file GRCh38_full_analysis_set_plus_decoy_hla.fa.alt \
     --out_bam wasp_joint/sample_wasp_filtered.bam

Key guarantees:

* **Automatic discovery and byte-identical no-op**: when ``--alt-file`` is
  omitted, WASP2 automatically checks ``<reference>.alt`` (and the resolved
  symlink target's ``.alt`` sibling). When no ``.alt`` file is present,
  filtering executes as a byte-identical no-op with no
  ``alt_contig_projection`` block added to the audit JSON.
* **Fail-closed CLI validation (exit code 2)**: ``--alt-file`` applies
  strictly to ``--variants indel`` and ``--variants joint`` bundles. Passing
  ``--alt-file`` with an SNV bundle, positional SNV BAMs, or a missing or
  unreadable path exits immediately with exit code **2** without writing output
  BAMs.
* **Strict per-competitor exemption criteria**: a BAM competitor set for a
  focal locus is exempted **only** when every listed BAM competitor is a
  GRCh38 ``*_alt`` contig that has:

  1. Exactly one unambiguous primary SAM alignment (flag ``0`` or ``16``) in
     the ``.alt`` file onto a non-ALT primary contig whose total CIGAR query
     consumption matches the ALT contig length in ``.fai``.
  2. A single contiguous ungapped alignment block (``M`` or ``=``, never
     crossing ``I``, ``D``, ``S``, ``H``, or ``X``) covering the entire
     oriented decoy window.
  3. A projected primary interval on the exact focal chromosome covering the
     focal reference allele plus at least ``±25 bp`` flanks on both sides.
  4. Exact canonical ``A/C/G/T`` base-for-base sequence identity between the
     oriented ALT decoy sequence and the projected primary reference sequence,
     matching the focal reference allele.

* **Repeat-completion competitors are never exempted**: competitors discovered
  by whole-FASTA repeat certification or ``--complete-repeat-searches`` carry
  no ``.alt`` projection provenance and are always preserved.

SNV Phasing, Multi-Donor Blocks, and Paired-Read Resolution
-----------------------------------------------------------

Single-Sample SNV Phasing
~~~~~~~~~~~~~~~~~~~~~~~~~

For ``--variants snv`` with one donor selected via ``--samples``, the mapper
accepts single-end and paired-end reads with VCF, VCF.GZ, BCF, or PGEN inputs.
By default it reads phase per heterozygous site:

* Sites sharing a VCF phase set (``FORMAT/PS``) use the two-haplotype swap
  path.
* Phased calls without a ``PS`` tag share an implicit phase block on their
  chromosome.
* Each distinct ``FORMAT/PS`` block and each unphased site can vary
  independently. For example, a fragment spanning one phased block and one
  unphased SNV has four compatible allele assignments; if the observed
  fragment matches one, the mapper emits the other three for remapping, and
  all emitted children must pass ``filter-remapped``.

Phase flags:

* Default (neither flag): use supported genotype phase information per site
  and phase set.
* ``--phased``: require phased heterozygotes throughout the selected donor
  input (including unmasked backgrounds in indel/joint mode).
* ``--unphased``: treat every heterozygous site independently. Requires
  single-sample SNV mode; combining ``--unphased`` with multiple samples fails
  closed with exit code **2**.

Multi-Donor Phase Block Preservation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When multiple donors are supplied to ``--samples`` in ``--variants snv`` mode:

* WASP2 carries donor-specific phase blocks and selected multiallelic allele
  indices through SNV remapping across both the native Rust engine and the
  Python pipeline.
* Consistent overlapping mate pairs are preserved cleanly, and both mates
  always receive the same allele at any shared variant site.
* Sample selection accepts repeated ``--samples`` / ``-s``, comma-separated
  names, or a file with one sample per line. Selections preserve input order,
  ignore blank entries, remove duplicates, and reject explicitly empty
  selections.
* When a read or read pair exceeds ``--max-seqs`` (default **64**):

  * **Single-sample SNV mode** discards the read or pair in full and records
    the count under ``phase_telemetry.dropped_exceeded_max_seqs`` in the
    make-reads JSON.
  * **Multi-sample SNV mode** keeps the first ``--max-seqs`` swaps in
    deterministic allele order, independent of the order in which donor names
    were passed to ``--samples``.

Conflicting Paired-Read Mate Resolution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

During SNV remapping, both mates of a pair receive consistent allele
assignments at any site covered by both mates. If discordant primary mates
still disagree on ``REF`` vs. ``ALT`` at a site during downstream counting,
``wasp2-count`` resolves the conflict deterministically by withholding the
allele vote and consuming the fragment at that conflicting site so later sites
cannot claim it (see :doc:`counting`).

Command Reference
-----------------

``make-reads``
~~~~~~~~~~~~~~

.. code-block:: bash

   wasp2-map make-reads [OPTIONS] BAM VARIANTS

**Standard options:**

* ``-s`` / ``--samples`` / ``--sample`` / ``--samps``: one or more samples
  (repeated flag, comma-separated string, or file with one sample per line)
* ``-o`` / ``--out_dir`` / ``--outdir`` / ``--out``: output directory
* ``-t`` / ``--temp_loc`` / ``--temp``: retain intermediate files in this
  directory instead of using a temporary directory
* ``-j`` / ``--out_json`` / ``--json`` / ``--outjson``: metadata JSON output
  path (defaults to ``<BAM_PREFIX>_wasp_data_files.json``)
* ``--variants <snv|indel|joint>``: variant class to remap (default: ``snv``)
* ``--reference <FASTA>``: indexed reference FASTA (``.fai`` required) for
  ``--variants indel`` or ``--variants joint``
* ``--fastq-r1 <FASTQ>``: original R1 FASTQ (``.fq`` or ``.fq.gz``) for
  ``--variants indel|joint``
* ``--fastq-r2 <FASTQ>``: original paired-end R2 FASTQ for
  ``--variants indel|joint`` (omit for single-end)
* ``--indel-capture-supplement <none|focal-patch|focal-patch-v2>``: rescue
  missed or clipped paired-end indel reads (default: ``focal-patch-v2`` for
  paired FASTQs; automatically disabled when omitted for single-end or
  ``--bam-unclipped-fallback``)
* ``--paired`` / ``--single``: specify paired-end or single-end reads
  (auto-detected from the BAM by default)
* ``--phased`` / ``--unphased``: control genotype phasing policy
* ``--max-indel-len <INT>``: maximum indel length in bases, 1–20 for
  ``indel`` and ``joint`` modes (default: **20**)
* ``--biallelic-only`` / ``--include-multiallelic``: keep only biallelic
  sites (default: ``--biallelic-only``)
* ``--max-seqs <INT>``: maximum alternate sequences per read or pair
  (default: **64**, ``>= 1``)
* ``--threads <INT>``: alignment processing threads (default: **1**, ``>= 1``)

**Advanced mapping options:**

* ``--bam-unclipped-fallback``: allow BAM-only unclipped template
  reconstruction when ``--fastq-r1`` / ``--fastq-r2`` are omitted
* ``--indel-constructor <twin5p|shared-footprint>``: indel read
  reconstruction strategy (default: ``twin5p``)
* ``--indel-background-policy <marginalized|robust-agreement|maximized>``:
  neighboring heterozygous background policy (default: ``marginalized``)
* ``--mask-snvs-bed <BED>``: optional 0-based BED of held-out validating SNPs
  to IUPAC-mask symmetrically across target paths in ``indel`` / ``joint``
  mode
* ``--bwa-bin <PATH>``: explicit ``bwa`` executable path when
  ``--indel-capture-supplement focal-patch`` is enabled
* ``--insert-qual <INT>``: Phred quality (0–60) for inferred extension bases
  (default: **20** in ``indel`` / ``joint`` mode, **30** in ``snv`` mode)

**Legacy compatibility flags:**

* ``--indels`` / ``--snps-only`` (hidden): prefer ``--variants {snv|indel|joint}``.
  Passing ``--indels`` together with ``--reference`` routes to
  ``--variants joint``; passing ``--indels`` without ``--reference`` fails
  with exit code 2.

``filter-remapped``
~~~~~~~~~~~~~~~~~~~

.. code-block:: bash

   wasp2-map filter-remapped [OPTIONS] REMAPPED_BAM [TO_REMAP_BAM] [KEEP_BAM]

**Standard options:**

* ``-j`` / ``--wasp_data_json`` / ``--wasp-data-json`` / ``--json``: load
  Step 1 paths, schema, and settings saved by ``make-reads`` (required for
  ``indel`` / ``joint`` bundles)
* ``-o`` / ``--out_bam`` / ``--outbam`` / ``--out``: output WASP-filtered BAM
  path (merged with ``*_keep.bam`` reads that never required remapping)
* ``--remap_keep_bam <BAM>``: also write only the retained remapped reads to
  this BAM file
* ``--remap_keep_file <TXT>``: also write retained read names to this text
  file
* ``--threads <INT>``: alignment processing threads (default: **1**, ``>= 1``)

**Advanced mapping options:**

* ``--indel-constructor <twin5p|shared-footprint>``: verify that the indel
  reconstruction method matches the one saved by ``make-reads`` (fails closed
  on mismatch)
* ``--indel-background-policy <marginalized|robust-agreement|maximized>``:
  choose how to combine evidence across possible neighboring genotypes
* ``--alt-file <ALT_SAM>``: explicit GRCh38 ``.alt`` SAM file for the strict
  ALT-contig projection guard in ``--variants indel`` or ``--variants joint``
  bundles (auto-discovers ``<reference>.alt`` when omitted; exits with code 2
  on SNV bundles, positional BAM inputs, or missing/unreadable paths)
* ``--same-locus-slop <INT>``: allowed positional displacement in bases when
  checking SNV remapping (default: **0**, ``>= 0``)

**Experimental options:**

* ``--emit-haplotype-inferred`` / ``--no-emit-haplotype-inferred`` (default:
  disabled): record evidence inferred from neighboring phased variants
  separately from direct allele counts
* ``--complete-repeat-searches`` / ``--no-complete-repeat-searches`` (default:
  disabled): run a heuristic second BWA search for unresolved repeat
  placements
* ``--bwa-index <PREFIX>``: optional BWA index prefix for
  ``--complete-repeat-searches`` (defaults to Step 1 ``--reference``)

**Legacy compatibility flags:**

* ``--use-rust`` / ``--no-rust`` (hidden): deprecated compatibility flag;
  remapping filtering always requires the native Rust extension, so passing
  ``--no-rust`` fails closed immediately with exit code **2** (and
  ``use_rust=False`` in the Python API raises ``ValueError``).

Interpreting Outputs
--------------------

Common outcomes after ``filter-remapped``:

* Reads kept because all counterfactual allele swaps remap cleanly to the
  same locus without disqualifying decoy/repeat competitors.
* Reads dropped because one or more allele swaps remap elsewhere, fail to
  remap cleanly, or hit an unresolved competing repeat placement.
* For ``indel`` and ``joint`` runs, ``filter-remapped`` embeds a
  ``wasp2_combinatorics_provenance:`` header comment in the filtered BAM so
  downstream ``wasp2-count`` commands can verify Step 1/Step 2 provenance.

See :doc:`/methods/mapping_filter` for the full algorithmic specification.

Next Steps
----------

* :doc:`counting` to count alleles from the WASP-filtered BAM
* :doc:`analysis` to test for allelic imbalance
