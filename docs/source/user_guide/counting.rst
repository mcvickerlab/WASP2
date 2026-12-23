Counting Module
===============

Overview
--------

``wasp2-count`` counts reads supporting reference and alternate alleles at
biallelic variant positions in BAM files using WASP2's native Rust counting
engines.

It provides three commands:

* ``count-variants``: bulk allele counting for SNVs, indels (1–20 bp), or
  joint SNV+indel panels
* ``count-cohort``: locked multi-donor bulk SNV counting from a donor manifest
* ``count-variants-sc``: barcode-scoped single-cell counting for
  ``CB``-tagged BAMs (SNVs, indels, or joint)

Bulk Counting (``count-variants``)
----------------------------------

SNV-Only Counting (Default: ``--variants snv``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Basic usage:

.. code-block:: bash

   wasp2-count count-variants sample.bam variants.vcf.gz --out_file counts.tsv

With sample filtering and region annotation:

.. code-block:: bash

   wasp2-count count-variants \
     sample.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --region genes.gtf \
     --out_file counts.tsv

Supported region files for bulk SNV counting:

* BED
* MACS2 ``narrowPeak`` / ``broadPeak``
* GTF
* GFF3

For GTF/GFF3 inputs, WASP2 derives interval annotations from feature rows and
selects ``exon``, then ``transcript``, then ``gene`` features by default.
Use ``--gene_feature`` to choose explicitly, ``--gene_attribute`` to choose
the feature identifier (default ``<feature>_id`` in GTF, ``ID`` in GFF3), and
``--gene_parent`` to choose the parent grouping attribute (default
``transcript_id`` in GTF, ``Parent`` in GFF3). Feature and parent identifiers
must be present and nonempty on every selected annotation row.

Direct and Joint Indel Counting (``--variants indel|joint``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In v1.5.0, ``count-variants`` supports biallelic indels up to 20 bp alone
(``--variants indel``) or together with SNVs (``--variants joint``) on both
WASP2-certified BAMs and ordinary indexed BAMs:

.. code-block:: bash

   # Joint SNV + indel counting on a WASP2-filtered BAM (certified header)
   wasp2-count count-variants \
     sample_wasp_filtered.bam \
     variants.vcf.gz \
     --samples SAMPLE1 \
     --variants joint \
     --reference genome.fa \
     --region peaks.bed \
     --out_file joint_counts.tsv

   # Direct joint counting on an ordinary indexed BAM with a restricted target panel
   wasp2-count count-variants \
     sample.bam \
     target_panel.vcf.gz \
     --samples SAMPLE1 \
     --variants joint \
     --reference genome.fa \
     --background-vcf full_donor.vcf.gz \
     --region peaks.bed \
     --out_file direct_counts.tsv

How the two routes behave:

* **Certified WASP2 BAMs** (produced by ``wasp2-map filter-remapped`` in
  ``indel``/``joint`` mode and carrying a ``wasp2_combinatorics_provenance:``
  header comment): WASP2 verifies reference and VCF provenance against the
  certificate. Certified BAMs use the original mapping VCF (do not pass
  ``--background-vcf``) and support ``--mask-snvs-bed`` plus experimental
  ``--emit-capture-offset`` and ``--emit-haplotype-inferred`` outputs. In
  certified ``--variants joint`` mode (bulk and single-cell), unmasked
  biallelic heterozygous SNVs for the selected donor must be phased
  (``0|1`` or ``1|0``), matching ``wasp2-map make-reads --variants joint``;
  unphased heterozygous SNVs fail closed with exit code **2**.
* **Ordinary indexed BAMs (genotype-aware Rust direct counting)**: when no
  combinatorics provenance header is present, WASP2 invokes the native Rust
  genotype-context counting engine (``BamCounter.count_direct_fragments``).
  It constructs donor-specific REF and ALT haplotype templates with flanking
  context from ``--reference`` (indexed ``.fai`` required) and the indexed
  donor VCF (``--background-vcf``, defaulting to the input VCF), and scores
  read sequences directly across equivalent gap placements rather than relying
  on raw CIGAR alignment positions alone. Direct ordinary-BAM counting in
  ``--variants joint`` mode supports both phased (``0|1``/``1|0``) and unphased
  (``0/1``/``1/0``) heterozygous SNVs and indels.

  * Direct counting requires a single donor present in the genotype VCF,
    indexed VCF.GZ or BCF donor input, biallelic targets, and BED/peak
    intervals (GTF/GFF3 and ``--vcf-bed`` / ``--intersect-bed`` overrides are
    rejected).
  * When counting a subset target panel on an ordinary BAM, pass the full
    donor VCF via ``--background-vcf`` (including homozygous ALT sites and
    neighboring indels) so flanking haplotype context is complete. Missing
    neighboring variants can bias direct indel counts.
  * Direct counting writes a companion audit table ``<out_file>.evidence.tsv``
    recording per-target status, exclusion reasons, haplotype path count, and
    ``REF``, ``ALT``, ``OTHER``, ``AMBIGUOUS``, and ``INSUFFICIENT`` counts
    separately from zero coverage, and emits a stderr warning noting that
    direct counting does not correct mapping bias.

Fragment Voting, Mate Resolution, and RNA ``CIGAR N`` Splice-Gap Handling
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

WASP2 v1.5.0 unifies primary SNV fragment voting across standalone and joint
counting:

* **Primary-only alignments**: standalone and joint SNV counting examine
  mapped primary alignments only
  (``!unmapped && !secondary && !supplementary``). Bulk SNV counting admits
  duplicate-marked records; single-cell SNV counting excludes duplicate-marked
  records; direct indel counting excludes both duplicate-marked and QC-failed
  records in bulk and single-cell modes.
* **Fragment identity and order-independent reduction**: observations are
  grouped by ``(RG, query_name)`` (with untagged reads sharing the empty
  ``""`` read-group namespace; single-cell counting scopes first by cell
  barcode ``CB``). Within a fragment at a site, a binary ``REF`` or ``ALT``
  call takes precedence over ``OTHER``. Conflicting ``REF`` and ``ALT``
  observations (such as discordant opposite mates or repeated same-end
  records) withhold the vote and consume the fragment at that site so later
  sites cannot claim it. Paired alignments with invalid end flags (both or
  neither read-end bits set) withhold the fragment at the affected target.
* **First-eligible base rule for bulk SNVs**: in bulk SNV counting, each
  fragment contributes at most once per chromosome (or per region in
  ``--dedup-scope per-region`` mode). The first eligible base in variant
  traversal order casts the vote.
* **RNA ``CIGAR N`` splice-gap handling**:

  * At SNV sites, a spliced intron (``CIGAR N`` / ``RefSkip``) or deletion
    supplies no base, so the read does not consume the fragment at an intronic
    SNV and a mate or downstream exonic SNV can still contribute.
  * At indel sites in the genotype-aware Rust indel counter and combinatorics
    indel workflow, reads carrying a ``CIGAR N`` splice gap at the indel
    locus are conservatively withheld (``INSUFFICIENT`` / fail-closed
    spliced-junction guard), while unspliced exonic reads spanning the indel
    are counted normally.

Feature and Region Fragment Accounting
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use ``--dedup-scope`` in ``--variants indel`` or ``--variants joint`` mode to
control fragment deduplication across nearby SNPs and indels:

* ``auto`` (default): uses ``per-region`` when ``--region`` is provided so
  each original fragment contributes at most 1 vote per region across SNPs
  and indels combined; otherwise uses ``per-target``.
* ``per-region``: deduplicates fragments once per region (or per chromosome if
  no region file is provided).
* ``per-target``: counts each fragment at most once per individual variant
  target.

In single-cell direct/joint counting with ``--feature`` / ``--region``,
per-site counts remain in ``adata.layers`` while feature-conserved counts
(at most one vote per cell per fragment per feature, even across overlapping
peaks) are stored in ``adata.obsm["feature_ref"]`` and
``adata.obsm["feature_alt"]`` indexed by ``adata.uns["feature"]``.

Sample Selection and Multi-Sample Options
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``--samples`` / ``-s`` accepts repeated flags, comma-separated names, or a
file with one sample per line. These forms are equivalent:

.. code-block:: bash

   wasp2-count count-variants input.bam variants.vcf.gz -s donor1 -s donor2
   wasp2-count count-variants input.bam variants.vcf.gz -s donor1,donor2
   wasp2-count count-variants input.bam variants.vcf.gz -s samples.txt

Blank entries are ignored, duplicates retain their first occurrence, and an
explicitly empty selection is rejected.

* For one sample, heterozygous sites are selected.
* For multiple samples in bulk ``--variants snv`` mode, sites whose combined
  ALT allele count is between ``1`` and ``2 * number_of_samples - 1`` are
  retained (so opposite homozygotes can retain a site even without a
  heterozygote). Multi-sample ``count-variants`` writes shared allele counts,
  not separate per-donor tables; use ``count-cohort`` for per-donor counting.

Command Options for ``count-variants``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Standard options:**

* ``-s`` / ``--samples`` / ``--sample`` / ``--samps``: sample selection
* ``-r`` / ``--region`` / ``--regions`` / ``--region_file`` /
  ``--regions_file``: region/annotation file (BED, MACS2 peak, GTF, or GFF3)
* ``-o`` / ``--out_file`` / ``--outfile`` / ``--out``: output TSV path
  (default: ``counts.tsv``)
* ``-t`` / ``--temp_loc`` / ``--temp``: retain intermediate files in this
  directory
* ``--variants <snv|indel|joint>``: variant class to count (default: ``snv``)
* ``--reference <FASTA>``: indexed reference FASTA (``.fai`` required for
  ``--variants indel|joint``)
* ``--max-indel-len <INT>``: maximum indel length in bases, 1–20 for
  ``indel`` and ``joint`` modes (default: **20**)
* ``--mask-snvs-bed <BED>``: optional 0-based BED of held-out validating SNPs
  matching Step 1 provenance (certified BAMs)
* ``--use_region_names``: use the fourth BED column as the region identifier
  instead of coordinates
* ``--gene_feature`` / ``--feature`` / ``--feat``: GTF/GFF3 feature type
* ``--gene_attribute`` / ``--attribute`` / ``--attributes`` / ``--attrs`` /
  ``--attr``: GTF/GFF3 feature ID attribute
* ``--gene_parent`` / ``--parent`` / ``--parent_feature`` /
  ``--parent_attribute``: GTF/GFF3 parent grouping attribute
* ``--vcf-bed <BED>``: optional precomputed VCF BED file (SNV mode)
* ``--intersect-bed <BED>``: optional precomputed intersect BED file (SNV mode)
* ``--biallelic-only`` / ``--include-multiallelic``: biallelic variants only
  (required; ``--include-multiallelic`` is rejected)

**Advanced counting options:**

* ``--background-vcf <VCF>``: indexed donor VCF/BCF for ordinary BAMs in
  ``indel`` or ``joint`` mode (defaults to input VCF; rejected in ``snv`` mode
  and on certified BAMs)
* ``--dedup-scope <auto|per-region|per-target>``: original-fragment
  deduplication scope in ``indel`` / ``joint`` mode (default: ``auto``)

**Experimental options (certified BAMs only):**

* ``--emit-capture-offset <JSON_OR_FLOAT>``: write capture-offset adjusted
  estimates to a companion table without changing raw counts
* ``--emit-haplotype-inferred`` / ``--no-emit-haplotype-inferred`` (default:
  disabled): record evidence inferred from neighboring phased variants
  separately from direct allele counts

Bulk Output Columns
~~~~~~~~~~~~~~~~~~~

Output columns always include ``chrom``, ``pos`` (or ``pos0`` / ``pos``
depending on input path), ``ref``, ``alt``, ``ref_count``, ``alt_count``, and
``other_count``. When sample filtering is active, genotype columns (``GT`` or
per-sample columns) are included. When region annotation is active, region or
gene/parent columns are included.

Locked Cohort Counting (``count-cohort``)
-----------------------------------------

``count-cohort`` makes the donor-to-VCF-to-BAM relationship explicit for
multi-donor studies. Its manifest must contain exactly three tab-separated
columns:

.. code-block:: text

   donor_id	vcf_sample	bam
   donor1	VCF_sample_1	/path/to/donor1.bam
   donor2	VCF_sample_2	/path/to/donor2.bam

Each row must identify one final merged, WASP-filtered, deduplicated, indexed
BAM. The cohort VCF (``.vcf.gz``, ``.vcf.bgz``, or ``.bcf``) must be indexed
and contain every ``vcf_sample``. ``count-cohort`` applies biallelic-SNV
selection (excluding multi-allelic records and indels) and records that policy
in ``count_manifest.json``.

.. code-block:: bash

   # Independent SNV counts restricted to ATAC peaks
   wasp2-count count-cohort \
     donors.tsv variants.vcf.gz cohort_snv_counts \
     --unit snv --regions peaks.bed

   # Peak-feature counts (default uses fourth BED column as region name)
   wasp2-count count-cohort \
     donors.tsv variants.vcf.gz cohort_feature_counts \
     --unit feature --regions peaks.bed

Options for ``count-cohort``:

* ``--unit <snv|feature|peak>`` (required): statistical unit (``peak`` is an
  alias for ``feature``)
* ``-r`` / ``--regions`` / ``--region <BED>``: optional SNV inclusion mask in
  ``snv`` mode; required feature definitions in ``feature`` / ``peak`` mode
* ``--use-region-names`` / ``--use-region-coordinates``: use the fourth region
  column as the feature identifier (default: ``--use-region-names``)

``count-cohort`` refuses to overwrite an existing output directory. It claims
the directory atomically and publishes ``count_manifest.json`` last as the
commit marker after hashing and rechecking every input.

Single-Cell ATAC Counting (``count-variants-sc``)
-------------------------------------------------

Single-cell counting is designed for **scATAC-seq** data. It requires a BAM
with ``CB`` tags and a positional one-column barcode whitelist (one barcode
per line, no header).

.. code-block:: bash

   # SNV counting
   wasp2-count count-variants-sc \
     sc_atac.bam \
     variants.vcf.gz \
     barcodes.tsv \
     --samples SAMPLE1 \
     --feature peaks.bed \
     --out_file allele_counts.h5ad

   # Direct or certified joint SNV + indel single-cell counting
   wasp2-count count-variants-sc \
     sc_atac.bam \
     variants.vcf.gz \
     barcodes.tsv \
     --samples SAMPLE1 \
     --variants joint \
     --reference genome.fa \
     --feature peaks.bed \
     --out_file allele_counts_joint.h5ad

Key options and behavior:

* ``barcodes.tsv`` is a positional argument, not ``--barcode_map``.
* ``-f`` / ``--feature`` / ``--features`` / ``--feat`` and ``-r`` /
  ``--region`` / ``--regions`` are aliases accepting BED or MACS2 peak files
  (GTF/GFF3 are supported only by bulk ``count-variants``).
* ``--variants <snv|indel|joint>`` (default: ``snv``), ``--reference``
  (indexed FASTA for ordinary BAMs in ``indel``/``joint`` mode; optional on
  certified BAMs), ``--background-vcf`` (indexed donor VCF/BCF for ordinary
  BAMs in ``indel``/``joint`` mode; rejected in ``snv`` mode), and
  ``--max-indel-len`` (1–20 bp, default **20**).
* ``-o`` / ``--out_file`` / ``--outfile`` / ``--out`` defaults to
  ``allele_counts.h5ad``.
* Fragment seen-name deduplication is scoped to ``(cell barcode, chromosome)``
  (and read group ``RG``), so identical query names in different cells never
  suppress each other.

See :doc:`/user_guide/single_cell` for AnnData layer structure, phasing
selection behavior, and Zarr/Parquet export recipes.

Compatibility Notes and Legacy Flag Aliases (v1.5.0)
----------------------------------------------------

The following legacy flags remain registered (hidden from default ``--help``)
in v1.5.0 for script compatibility:

* **Bulk ``count-variants``**:

  * ``--include-indels`` / ``--no-indels``: prefer
    ``--variants {snv|indel|joint}``. Passing ``--include-indels`` together
    with ``--reference`` routes to ``--variants joint``; passing
    ``--include-indels`` without ``--reference`` fails with exit code 2.
  * ``--use-rust`` / ``--no-rust``: retained for compatibility; the native
    Rust counter is required, so passing ``--no-rust`` fails closed immediately
    with exit code **2** (and ``use_rust=False`` in the Python API raises
    ``ValueError``).
  * ``--admission-mode <expanded-1b|common-support-1a>``: retained for
    certified BAMs (default ``expanded-1b``).

* **Single-cell ``count-variants-sc``**:

  * ``--indels`` / ``--snps-only``: prefer ``--variants {snv|indel|joint}``.
    Passing ``--indels`` routes to ``--variants joint`` when ``--variants`` is
    ``snv``.

* **Primary-only alignment migration note**: excluding secondary and
  supplementary alignments in v1.5.0 intentionally reduces inflated counts at
  multimapping and pseudogene loci compared with earlier releases. Keep prior
  count outputs tagged with their software version and recount matched
  comparison arms under a single WASP2 version.

Next Steps
----------

* :doc:`analysis` for statistical testing of allelic imbalance
* :doc:`/user_guide/single_cell` for barcode grouping and single-cell workflows
