WASP2 Algorithm Architecture & Design Decisions
===============================================

This document describes the core algorithms and engineering contracts in WASP2
for correcting reference mapping bias across SNVs and small indels (1–20 bp),
counting allele-specific fragments in bulk and single-cell data, and testing
allelic imbalance.

.. contents:: Contents
   :local:
   :depth: 2

The Problem: Reference Mapping Bias
-----------------------------------

Standard read aligners map sequencing reads against a linear reference genome.
When a read originates from the alternate allele at a heterozygous site, it
carries a mismatch or alignment gap relative to the reference:

.. code-block:: text

   Reference:  ...ACGT[A]CGTA...
   Read (ref): ...ACGT[A]CGTA...  -> Maps perfectly (0 mismatches)
   Read (alt): ...ACGT[G]CGTA...  -> Maps with 1 mismatch

This asymmetry causes **reference mapping bias**: reads carrying the reference
allele map more easily and with higher alignment scores, inflating reference
allele counts. For insertions and deletions (indels), the bias is stronger
because gap-opening penalties, alignment boundary ambiguity, and exact-seed
dropout (for example, 6–20 bp insertions lacking an exact seed match in
linear aligners) disproportionately displace or clip alternate-allele reads.

Uncorrected mapping bias inflates reference counts, causing false-positive
allelic imbalance signals and biased effect sizes in QTL mapping.

SNV Allele-Swapping and Reference-Bias Filtering
------------------------------------------------

For SNVs (``--variants snv``, the default fast path), WASP2 implements the
WASP remap-and-filter strategy [vandeGeijn2015]_:

1. **Identify overlapping reads**: Find primary alignments overlapping
   heterozygous SNVs using interval trees (``coitrees``).
2. **Swap alleles**: Generate allele-swapped read (or read-pair) sequences for
   compatible haplotype assignments.
3. **Remap**: Align swapped FASTQ files using the **same aligner, version, and
   parameters** used for the initial BAM.
4. **Filter**: Retain only reads whose allele-swapped counterparts remap to the
   same genomic locus.

Mathematical Justification
^^^^^^^^^^^^^^^^^^^^^^^^^^

Let :math:`M(r)` denote the mapping location of read :math:`r`, and let
:math:`r'` denote an allele-swapped counterpart of :math:`r`. A read passes the
SNV filter if and only if:

.. math::

   M(r) = M(r')

Under deterministic, position-dependent alignment scoring, filtering ensures
that each retained read maps identically regardless of which allele it carries,
equalizing mapping probability across alleles:

.. math::

   P(\text{map} \mid \text{ref allele}) \approx P(\text{map} \mid \text{alt allele})

See [vandeGeijn2015]_ for the original derivation. The equality is exact under
deterministic mapping and approximate when an aligner uses stochastic
tie-breaking or heuristic multi-mapper resolution.

Haplotype Generation and Phase Sets
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When a read or read pair overlaps multiple heterozygous SNVs, WASP2 generates
compatible haplotype combinations up to ``--max-seqs`` (default: 64):

- **Single-sample SNV mode** (default): respects per-site genotypes and VCF
  phase-set blocks (``FORMAT/PS``). Sites within one phased block share two
  haplotypes; each distinct phase set and each unphased site varies
  independently. Both mates receive the same allele at any shared variant
  position. Pass ``--phased`` to require phased heterozygotes across the
  selected donor input, or ``--unphased`` to treat every heterozygote
  independently. Fragments exceeding ``--max-seqs`` are discarded in full and
  recorded under ``phase_telemetry.dropped_exceeded_max_seqs`` in the
  ``make-reads`` JSON output.
- **Multi-sample SNV mode**: enumerates alternate allele swaps in deterministic
  allele order independent of sample order, keeping the first ``--max-seqs``
  swaps when the limit is reached.

Alignment Flag Filter Contract (v1.5.0)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

WASP2 applies **primary-only alignment filtering** internally across remap
filtering (alongside proper-pair checks for paired-end remapping) and allele
counting, excluding unmapped (``0x4``), secondary (``0x100``), and
supplementary (``0x800``) alignments (combined SAM bitmask ``0x904``).

Duplicate (``0x400``) and QC-fail (``0x200``) handling depends on the counting
route:

- **Bulk SNV counting**: retains duplicates (``0x400``) and does not strip
  QC-fail alignments internally.
- **Single-cell SNV counting**: excludes duplicates (``0x400``).
- **Direct indel and joint counting**: excludes both duplicates (``0x400``) and
  QC-fail (``0x200``) alignments.

If your bulk SNV pipeline requires removing duplicates (or pre-filtering
unmapped, secondary, supplementary, and duplicate reads) before running WASP2,
filter upstream with ``samtools view``:

.. code-block:: bash

   # Remove duplicates (0x400) before bulk SNV counting
   samtools view -b -F 0x400 in.bam -o dedup.bam

   # Exclude unmapped (0x4) | secondary (0x100) | duplicate (0x400) | supplementary (0x800)
   samtools view -b -F 0xD04 in.bam -o filtered.bam

In SNV mode, exact locus matching (``--same-locus-slop 0``, default) is
enforced for both single-end reads and paired-end mates. Both mates of a read
pair must remap to their original coordinates and maintain consistent pairing
for the pair to be retained.

Conflicting Paired-Read Mate Resolution
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To prevent paired-end fragments from being double-counted or biased by record
ordering, WASP2 scopes bulk fragment identity by ``(RG, QNAME)`` per chromosome
(untagged reads share the empty read-group namespace) and applies an
order-independent fragment-level reduction (``FragmentVote``):

- **Malformed mate flags**: paired records (``0x1``) must carry exactly one
  end bit (either first-in-template ``0x40`` or last-in-template ``0x80``,
  never both or neither). Any malformed mate withholds the entire fragment at
  that target regardless of BAM record order.
- **Mate agreement and conflict resolution**: if both mates overlap the same
  variant and agree on ``REF`` or ``ALT``, the fragment contributes a single
  vote. A binary ``REF``/``ALT`` call takes precedence over an ``OTHER`` base
  call. If one mate supports ``REF`` and the other supports ``ALT``, the
  fragment is marked ``Conflict`` (ambiguous) and withheld even if additional
  records repeat either allele.

RNA ``CIGAR N`` Splice-Gap Handling
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

RNA-seq alignments contain spliced introns encoded as ``CIGAR N``
(``RefSkip``) operations. WASP2 treats ``CIGAR N`` strictly as non-aligned
genomic skips across all stages:

- **Intersection and remapping**: only exonic aligned blocks are intersected
  with variants; intronic variants spanned by ``CIGAR N`` are excluded and
  return no mappable query position during allele swapping.
- **Allele counting**: ``CIGAR N`` advances reference coordinates without
  consuming read bases, preventing intronic variants from being mis-assigned
  or counted from spliced reads.
- **Indel rescue exclusion**: spliced primary alignments carrying ``CIGAR N``
  are tracked and excluded from genomic ``focal-patch-v2`` pre-capture rescue
  so exon-spanning reads are never re-anchored across intronic sequence.

Paired-End Indel and Joint Mapping Architecture
-----------------------------------------------

Linear-reference position-and-slop checks break down for indels because gap
placement is ambiguous in repetitive tracts and linear aligners drop reads
bearing 6–20 bp insertions before remapping begins. WASP2 provides a dedicated
haplotype-combinatorics engine for 1–20 bp indels (``--variants indel``) and
unified single-pass SNV + indel analysis (``--variants joint``).

Instead of relying on linear CIGAR slop heuristics, standard aligners
(``bwa mem`` or ``bowtie2``) are used solely to discover off-target competitor
genomic windows. Final read admission and allele calling are evaluated in Rust
on donor and focal-counterfactual local haplotype paths.

Counterfactual Construction: ``Twin5p`` and ``shared-footprint``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For each focal indel cluster, ``wasp2-map make-reads`` constructs paired-end
counterfactual queries from the original sequencing templates (``--fastq-r1``
and ``--fastq-r2``, or BAM-only unclipped templates via
``--bam-unclipped-fallback``):

- ``twin5p`` **(default)**: constructs a 5'-anchored fixed-cycle counterfactual
  twin that preserves original read length across the alternate indel length,
  extending or trimming the 3' end on the local donor haplotype with
  configurable extension base quality (``--insert-qual``, default 20 in
  indel/joint mode).
- ``shared-footprint``: crops the counterfactual read pair to the shared
  homologous genomic footprint common to both focal alleles.

When neighboring heterozygous variants fall inside the same cluster window,
evidence is combined across active haplotype paths according to
``--indel-background-policy``: ``marginalized`` (default),
``robust-agreement`` (conservative), or ``maximized``.

Final admission in Rust scores observed and counterfactual pairs against donor
target paths and discovered off-target decoy windows using exact Pair-HMM
likelihoods, requiring both a placement margin of at least :math:`\ln(100)`
nats over competing genomic decoys and an allele log-likelihood ratio of at
least :math:`\ln(100)` nats. Any missing counterfactual alignment or
unenumerated ``MAPQ == 0`` multi-mapper (detected via ``XA``/``XS``/``AS`` and
secondary ``0x100`` accounting) fails closed as ``mapper_search_incomplete`` and
is never silently promoted to a pass.

Default Capture Supplement (``focal-patch-v2``)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Linear aligners suffer asymmetric initial-capture dropout when an
alternate-allele mate spans a 6–20 bp insertion or short-flank deletion and
lacks an exact seed match (such as BWA-MEM's default 19 bp SMEM seed).

When ``--variants indel`` or ``--variants joint`` is run with paired original
FASTQs (``--fastq-r1`` and ``--fastq-r2``), WASP2 enables
``--indel-capture-supplement focal-patch-v2`` by default (disabled
automatically for single-end data or ``--bam-unclipped-fallback``, or
explicitly via ``--indel-capture-supplement none``):

- **Phasing-free symmetry**: builds a compact local index containing strictly
  symmetric ``(patch_REF, patch_ALT)`` contigs built from reference flanks
  around each focal indel (1–20 bp) with zero neighboring cis-SNP substitutions.
  Pre-capture rescue is therefore invariant to haplotype phase switches or
  unphased ``0/1`` inputs.
- **Unbiased downstream certification**: read pairs already captured at a
  target cluster in the initial BAM skip patch querying. Rescued pairs retain
  all original genome alignments as off-target candidates, are emitted into the
  full-genome remap FASTQ batch, and must pass the exact same full-genome
  counterfactual and decoy-competition caller in ``filter-remapped``.

Bisect Sweep-Line Cluster Windowing
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

To group nearby focal variants and construct local haplotype windows across
whole-genome VCFs without quadratic scanning, ``make-reads`` uses a
prefix-maximum end-coordinate array paired with a ``bisect`` sweep-line
(``_indexed_window_expand_and_slice``):

- Runs in :math:`O(N + M \log(N/M) + K)` time for :math:`N` sorted donor sites,
  :math:`M` merged cluster spans, and :math:`K` emitted window-site
  memberships.
- Correctly expands cluster bounds across variable-length deletions spanning
  downstream SNVs and chained boundary-straddling deletions, producing output
  bitwise-identical to an exhaustive linear scan.

Bounded 262k-Pair FASTQ Streaming
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

During ``focal-patch-v2`` rescue, WASP2 builds the compact CSR syncmer patch
index upfront in Rust and streams the original ``(R1, R2)`` FASTQ files in
bounded batches of **262,144 read pairs** (``STREAM_PATCH_V2_BATCH_PAIRS``).
This keeps memory usage bounded and predictable regardless of total library
depth, enabling whole-genome paired-end processing without loading raw FASTQ
files into memory.

BAM Provenance Header and SAM Tags
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``wasp2-map filter-remapped`` preserves the original aligned sequences and
measured Phred base qualities unmodified while embedding machine-verifiable
provenance into the filtered BAM:

**BAM header comment** (``@CO``)

A single JSON-encoded header record prefixed with
``wasp2_combinatorics_provenance:`` records the schema
(``wasp2.combinatorics.bundle.v1``), ``variants_mode``, ``indel_constructor``,
``indel_background_policy``, ``indel_capture_supplement``, ``max_indel_len``,
``sample``, ``reference_sha256``, ``variant_sha256``, optional
``mask_snvs_bed_sha256``, and repeat-completion metadata. Downstream counting
verifies these digests before trusting any certified BAM tags.

**Per-record SAM tags**

.. list-table::
   :header-rows: 1
   :widths: 15 15 70

   * - Tag
     - Type
     - Semantics
   * - ``WI``
     - ``Z`` (string)
     - Comma-separated accepted target locus identifiers for this fragment.
   * - ``WA``
     - ``Z`` (string)
     - Comma-separated certified allele calls (``REF`` or ``ALT``) parallel
       to ``WI``.
   * - ``WC``
     - ``Z`` (string)
     - Comma-separated common-support admission tier flags (``1`` for nested
       1A+1B common support; ``0`` for 1B-only expanded admission).
   * - ``WP``
     - ``Z`` (string)
     - Constructor and background policy provenance string
       (``<constructor>:<background_policy>``).
   * - ``WS``
     - ``i`` (int)
     - Pure-SNV pileup gate: ``0`` prevents unapproved cluster-interior SNVs
       from being counted by the pure-SNV path; ``1`` permits verified bridging
       non-cluster SNVs in ``joint`` mode.

If the experimental ``--emit-haplotype-inferred`` flag is enabled, separate
``WH:Z`` and ``WT:Z`` tags store haplotype-inferred channels without altering
primary BAM membership or ``WI``/``WA`` direct focal counts.

Strict Fail-Closed GRCh38 ``.alt``-Contig Projection Guard
----------------------------------------------------------

GRCh38 reference assemblies with ALT scaffolds (``*_alt`` contigs) frequently
produce off-target alignments onto an ALT haplotype contig that represents the
exact same locus as the primary chromosome. Naive exclusion of all ``*_alt``
hits would be unsafe when an ALT contig actually differs from the primary
sequence or aligns ambiguously.

``wasp2-map filter-remapped`` implements a **strict, fail-closed
``.alt``-contig projection guard** (``src/wasp2/alt_projection.py``) that
automatically discovers ``<reference>.alt`` alongside ``--reference`` (or
accepts an explicit ``--alt-file`` path). When no ``.alt`` file is present,
the guard degrades cleanly as a no-op.

Four-Condition Verification Contract
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

For a focal locus, a BAM decoy/competitor set is exempted **only** when
**every** listed BAM competitor for that record/window is an ALT contig
(``*_alt``) satisfying all four conditions simultaneously:

1. **Unambiguous primary SAM projection**: the ALT contig has exactly one
   primary SAM alignment (``flag in {0, 16}``) in the ``.alt`` file onto a
   non-ALT primary reference contig, with total CIGAR query consumption equal
   to the ALT contig length in ``.fai``. Any unmapped (``0x4``), secondary
   (``0x100``), supplementary (``0x800``), or multi-hit SAM record poisons that
   ALT contig fail-closed.
2. **Contiguous ungapped alignment block**: a single contiguous ungapped
   ``M``/``=`` alignment block (never crossing ``I``, ``D``, ``S``, ``H``, or
   ``X``) covers the entire oriented decoy window.
3. **Focal chromosome and flank coverage**: the projected primary interval lies
   on the exact focal chromosome and covers the entire focal reference allele
   plus at least **±25 bp** flanks on both sides.
4. **Exact oriented ACGT sequence identity**: the oriented ALT decoy sequence
   and the projected primary reference sequence consist strictly of canonical
   ``A/C/G/T`` bases, match base-for-base across the full window, and match the
   focal reference allele exactly.

Soundness Guarantees
^^^^^^^^^^^^^^^^^^^^

- **Repeat-completion competitors are never exempted**: competitors discovered
  by whole-FASTA repeat certification or opt-in second-pass repeat searches
  carry no ``.alt`` projection provenance and are always preserved.
- **Per-locus soundness and fail-closed parsing**: exemptions are evaluated
  independently per focal locus. A corrupt or unreadable ``.alt`` file, a
  single non-ALT competitor, or any competitor failing any of the four checks
  aborts exemption and retains full decoy competition. Audit summaries are
  recorded under ``alt_contig_projection`` in the ``filter-remapped`` audit
  JSON.

Genotype-Aware Rust Counting and Single-Cell Fragment Accounting
----------------------------------------------------------------

WASP2 performs BAM allele counting in Rust (``wasp2_rust``) across both bulk
and single-cell workflows, supporting two distinct indel/joint counting routes
plus the fast SNV counter:

Provenance-Certified Indel and Joint Counting
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When ``wasp2-count count-variants`` (or ``count-variants-sc``) receives a
provenance-stamped BAM from ``wasp2-map filter-remapped`` in
``--variants indel`` or ``--variants joint`` mode:

1. Validates the ``@CO wasp2_combinatorics_provenance`` header against the
   input reference FASTA SHA-256, VCF SHA-256, donor sample, and variant mode.
2. Tallies certified focal calls from ``WI``/``WA``/``WC`` tags alongside
   pure-SNV pileup on records not barred by ``WS:i:0``.
3. Enforces at most one count per original paired-end fragment per target, and
   under ``--dedup-scope auto`` (default) deduplicates fragments per genomic
   region (``per-region``) whenever ``--region`` is provided so one fragment
   contributes at most one count across co-occurring SNVs and indels in the
   same peak or gene (``per-target`` when no region file is supplied).

Direct Genotype-Aware Rust Indel and Joint Counting
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When ``--variants indel`` or ``--variants joint`` is run on an ordinary
indexed BAM without a WASP2 combinatorics certificate (requiring
``--reference`` and optionally ``--background-vcf`` when counting a target
panel):

- Constructs donor-genotype-aware local ``REF`` and ``ALT`` sequence templates
  (±256 bp flanks incorporating neighboring homozygous ALT and donor indel
  context) so reads are evaluated on equal sequence backgrounds rather than
  fragile linear CIGAR offsets.
- Evaluates overlapping fragments in Rust (``BamCounter::count_direct_fragments``),
  resolving mates order-independently into ``REF``, ``ALT``, ``OTHER``,
  ``AMBIGUOUS``, or ``INSUFFICIENT`` fragment votes.

Barcode-Scoped Single-Cell Fragment Accounting
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Single-cell counting (``wasp2-count count-variants-sc``, backed by
``BamCounterSC`` in Rust) extends fragment accounting to barcode-tagged BAMs:

- **Barcode scoping**: reads the cell barcode from the ``CB`` SAM tag; reads
  lacking ``CB`` or absent from the user-supplied barcode whitelist are
  skipped. Fragment deduplication keys are scoped to ``(CB, RG, QNAME)`` per
  chromosome so each fragment contributes at most once per cell and chromosome.
- **Duplicate and mate rules**: single-cell counting filters PCR/optical
  duplicates (``0x400``), withholds malformed paired records and conflicting
  mates via ``FragmentVote``, and in SNV mode assigns each read to its earliest
  overlapping variant by encounter index (matching the archived Python
  reference).
- **Assay scope**: validated for scATAC-seq; the counter does **not** perform
  UMI-aware molecule collapsing for scRNA-seq. Output is written as an AnnData
  ``.h5ad`` file with ``cells × variants`` sparse ``ref``, ``alt``, and
  ``other`` layers and feature membership in ``uns['feature']``.

Statistical Inference Architecture
----------------------------------

``wasp2-analyze`` tests allelic imbalance per region (or per variant) using a
beta-binomial likelihood-ratio test (LRT) comparing the balanced null
(:math:`H_0: \mu = 0.5`) against an unconstrained alternative
(:math:`H_1: \mu \neq 0.5`), followed by Benjamini–Hochberg FDR correction.
Bulk inference runs in Rust; single-cell group-level and differential inference
run in Python/SciPy using shared Rust special-function primitives.

- **Phased vs. unphased likelihoods**: when phased genotypes (``0|1`` /
  ``1|0``) are active, counts within a multi-variant region are aligned to a
  consistent haplotype phase. In the unphased model, the first variant anchors
  the regional orientation and subsequent variants average over possible
  haplotype orientations. Co-localized SNV and indel observations sharing a
  1-based ``(chrom, pos)`` inside a region retain distinct ``(ref, alt)``
  deduplication keys so they are never collapsed together.

Single Dispersion and ``NumericPolicy::Auto``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Under the default ``--model single``, a global overdispersion parameter
:math:`\rho \in (0, 1)` is estimated under the balanced null (with endpoint
regularization :math:`\epsilon = 10^{-10}` to prevent division by zero in
:math:`\alpha = \mu(1 - \rho)/\rho`).

Rust bulk inference separates count storage (wide integers) from likelihood
arithmetic via ``NumericPolicy``:

- ``NumericPolicy::Auto`` (CLI default ``--numeric-policy centered``):
  selects ``Centered`` arithmetic for ``single`` dispersion whenever all
  retained regions have strictly positive adjusted counts and total adjusted
  depth :math:`\le 65{,}535`. If any region exceeds 65,535 adjusted reads or
  has zero adjusted counts, ``Auto`` falls back cleanly to ``Wide`` arithmetic
  without UInt16 overflow or wrapping.
- ``--numeric-policy original-csv``: replays the historical CSV-backed
  intermediate arithmetic contract for exact backward-compatibility regression
  checks against pre-Rust outputs.

Bounded Endpoint-Logit ``linear`` Dispersion
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Depth-dependent overdispersion (``--model linear``) models dispersion as a
logistic function of sequencing depth:

.. math::

   \rho(N) = \operatorname{expit}\!\left(d_1 + d_2 \cdot \frac{N - \text{center}}{\text{scale}}\right)

To keep optimization numerically stable and permutation-invariant without
clipping predictions at test time, Rust's default wheel compiles the bounded
endpoint-logit solver (``rust/src/analysis/linear_fit.rs``):

1. Aggregates observations into an exact sufficient count histogram keyed by
   ``(raw_depth, adjusted_depth, min(k, n - k))``, guaranteeing identical
   results under observation permutation or allele flips.
2. Parameterizes the linear predictor by the two logits at the minimum and
   maximum observed depths, each bounded to :math:`[-10, 10]`, ensuring the
   entire fitted line stays inside the historical fitting interval.
3. Initializes from the optimal constant (``single``) dispersion fit, evaluates
   multi-start 2D Nelder–Mead simplex trajectories in translated coordinates,
   and checks all four box edges and corners via bounded 1D minimization so a
   failed slope search can never produce a worse likelihood than the constant
   null fit.

The four inseparable parameters (``linear_d1``, ``linear_d2``,
``linear_depth_center``, ``linear_depth_scale``) are recorded together in
dispersion and provenance artifacts for per-donor and cohort workflows.

Pipeline Integration Summary
----------------------------

Minimal SNV workflow:

.. code-block:: bash

   # 1. Create allele-swapped FASTQs and mapping bundle JSON
   wasp2-map make-reads sample.bam variants.vcf.gz \
     --samples SAMPLE1 --out_dir wasp_snv

   # 2. Remap swapped FASTQs with the SAME aligner and parameters
   bwa mem -M -t 8 genome.fa \
     wasp_snv/sample_swapped_alleles_r1.fq \
     wasp_snv/sample_swapped_alleles_r2.fq | \
     samtools sort -o wasp_snv/sample_remapped.bam -
   samtools index wasp_snv/sample_remapped.bam

   # 3. Filter biased reads (merges keep_bam and indexes output automatically)
   wasp2-map filter-remapped \
     wasp_snv/sample_remapped.bam \
     --wasp_data_json wasp_snv/sample_wasp_data_files.json \
     --out_bam wasp_snv/sample_wasp_filtered.bam \
     --threads 4

   # 4. Count alleles and test imbalance
   wasp2-count count-variants wasp_snv/sample_wasp_filtered.bam variants.vcf.gz \
     --samples SAMPLE1 --region peaks.bed --out_file counts.tsv
   wasp2-analyze find-imbalance counts.tsv --model single --out_file ai_results.tsv

For complete unified SNV + Indel (``--variants joint``) and single-cell
walkthroughs, see the tutorials below.

See Also
--------

- :doc:`/user_guide/mapping` — mapping CLI options and phasing details
- :doc:`/user_guide/counting` — bulk and cohort counting options
- :doc:`/user_guide/analysis` — beta-binomial LRT, donor-local analysis, and defaults
- :doc:`/user_guide/single_cell` — barcode formats and AnnData schema
- :doc:`/tutorials/bulk_workflow` — end-to-end bulk SNV and joint SNV + Indel tutorial
- :doc:`/tutorials/single_cell_workflow` — end-to-end single-cell tutorial

References
----------

.. [vandeGeijn2015] van de Geijn B, McVicker G, Gilad Y, Pritchard JK (2015).
   WASP: allele-specific software for robust molecular quantitative trait
   locus discovery. *Nature Methods* 12:1061-1063.
   https://doi.org/10.1038/nmeth.3582
