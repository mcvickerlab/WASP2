Analysis Module
===============

Overview
--------

``wasp2-analyze`` runs beta-binomial allelic imbalance testing on bulk,
locked multi-donor cohort, or single-cell count outputs. The Python CLI calls
the native Rust engine for bulk and per-donor inference. Single-cell imbalance
and differential inference run in Python/SciPy with shared Rust numerical
primitives.

Commands:

* ``find-imbalance``: bulk and per-donor allelic imbalance from count TSVs or
  locked cohort count bundles
* ``find-imbalance-sc``: per-group single-cell imbalance from ``.h5ad`` counts
* ``compare-imbalance``: differential imbalance between single-cell groups

Bulk Analysis (``find-imbalance``)
----------------------------------

.. code-block:: bash

   wasp2-analyze find-imbalance \
     counts.tsv \
     --min 10 \
     --pseudocount 1 \
     --output ai_results.tsv

Dispersion Models and v1.5.0 Defaults
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``--model single`` (Default) and ``NumericPolicy::Auto``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The default dispersion model is ``--model single``, which fits a single global
overdispersion parameter :math:`\rho \in (0, 1)` across retained observations.

In v1.5.0, the CLI option ``--numeric-policy`` defaults to ``centered``, which
internally resolves via Rust's ``NumericPolicy::Auto`` when omitted on the
command line:

* **Automatic centered arithmetic**: uses centered beta-binomial arithmetic
  when ``--model single`` is active and every retained region has positive
  adjusted counts (``ref_count > 0`` and ``alt_count > 0`` after adding
  ``--pseudocount``) with total adjusted region depth :math:`\le 65{,}535`.
* **Seamless fallback to ``Wide``**: whenever centered arithmetic is
  inapplicable — including total adjusted region depth ``> 65,535``,
  non-positive adjusted counts (e.g., ``--pseudocount 0`` with zero counts),
  ``--model linear``, capture offsets (``--capture-offset-mode`` other than
  ``none``), or ``--experimental-context-calibration`` — the default policy
  falls back automatically to checked wide ``f64`` arithmetic without
  wrapping ``UInt16`` counts.
* **Fail-closed explicit ``--numeric-policy centered``**: passing
  ``--numeric-policy centered`` explicitly on the command line together with
  incompatible options (``--model linear``, capture offsets, or experimental
  context calibration) or incompatible data fails closed with exit code **2**.
* **Legacy archive replay (``--numeric-policy original-csv``)**: pass
  ``--numeric-policy original-csv`` explicitly when bit-for-bit reproduction
  of legacy archive intermediate arithmetic is required (counts within the
  archive's safe ``UInt16`` range use legacy precision; larger totals remain
  protected by checked wide arithmetic).

.. code-block:: bash

   # Default: --model single with automatic centered arithmetic + Wide fallback
   wasp2-analyze find-imbalance counts.tsv -o ai_results.tsv

   # Legacy archive replay
   wasp2-analyze find-imbalance counts.tsv \
     --numeric-policy original-csv \
     -o ai_results_legacy.tsv

``--model linear`` (Bounded Endpoint-Logit Optimizer by Default)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``--model linear`` models overdispersion as a logistic function of sequencing
depth :math:`N`:

.. math::

   \rho(N) = \operatorname{expit}\!\left(d_1 + d_2 \frac{N - c}{s}\right)

with raw depth :math:`N`, center :math:`c = -2\,\mathrm{pseudocount}`, and
scale :math:`s = 1`.

In v1.5.0, the repaired bounded endpoint-logit linear optimizer (Cargo
feature ``research-linear``) is **enabled in default Rust builds**
(queryable via ``wasp2_rust.research_linear_enabled()`` and recorded
automatically as ``software.research_linear`` in per-donor
``.provenance.json`` artifacts):

* Fits the balanced-null objective on a deterministic sufficient histogram of
  depth and counts, bounding logits within ``[-10, 10]`` at the observed
  depth endpoints in centered half-range-scaled coordinates before converting
  back to the four stored nuisance parameters ``linear_d1``, ``linear_d2``,
  ``linear_depth_center``, and ``linear_depth_scale``.
* Safeguards every fit against constant-dispersion reference solutions and
  boundary/edge optima so a failed slope search can never underperform a
  better flat fit.
* Uses wide ``f64`` arithmetic automatically (explicit
  ``--numeric-policy centered --model linear`` is rejected with exit code 2).

**When to choose ``--model single`` vs. ``--model linear``:**

* Keep ``--model single`` (with default ``NumericPolicy::Auto`` centered
  arithmetic) as the recommended default for general bulk RNA-seq, bulk
  ATAC-seq, per-donor, and target-panel analyses.
* Consider ``--model linear`` on **genome-wide variable-depth libraries** (such
  as ATAC-seq or ChIP-seq datasets spanning a wide sequencing-depth dynamic
  range across thousands of loci) where overdispersion varies systematically
  with coverage.
* **Limitation on small or narrow/constant-depth datasets:** on small target
  panels or libraries with a narrow/nearly constant depth range, the extra
  depth-slope parameter :math:`d_2` can overfit noisy depth-dispersion
  relationships; prefer ``--model single`` in those regimes.

.. code-block:: bash

   wasp2-analyze find-imbalance counts.tsv \
     --model linear \
     --output ai_linear.tsv

Standard Options for ``find-imbalance``
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

* ``--min`` / ``--min_count <INT>``: minimum total count threshold
  (default: **10**)
* ``-p`` / ``--ps`` / ``--pseudo`` / ``--pseudocount <INT>``: pseudocount
  added to both ``ref_count`` and ``alt_count`` before modeling (default:
  **1**; raw output counts exclude pseudocounts)
* ``-o`` / ``--out_file`` / ``--outfile`` / ``--output`` / ``--out <PATH>``:
  output TSV path (default: ``ai_results.tsv``)
* ``--phased``: use phased heterozygous genotypes for haplotype inference
  (default ignores phase; see strict validation rules below)
* ``-m`` / ``--model <single|linear>``: dispersion model (default: ``single``)
* ``--region-col`` / ``--region_col <COL>``: explicit feature/region column
  name (auto-detected when omitted on bulk TSVs; locked feature bundles use
  ``region``; standalone per-donor feature tables require this option)
* ``--groupby`` / ``--group`` / ``--parent_col`` / ``--parent <COL>``: group
  RNA features by an alternate parent column (such as ``gene_id``) before
  deduplication and fitting
* ``--per-variant`` / ``--snv-solo`` / ``--per_variant``: test each SNV
  independently even when a region column is present (cannot be combined with
  ``--region-col``)
* ``--numeric-policy <centered|original-csv>``: arithmetic policy for single
  dispersion (default: ``centered`` with automatic fallback to ``Wide`` when
  omitted; fail-closed when explicitly requested with incompatible options or
  data)

Donor-Local Bulk Analysis (``--scope per-donor``)
-------------------------------------------------

Locked cohort count bundles produced by ``wasp2-count count-cohort`` use
``donor_id`` as the canonical donor identifier. Pass the bundle directory,
its ``count_manifest.json``, or its locked ``counts.tsv.gz``:

.. code-block:: bash

   wasp2-analyze find-imbalance cohort_counts \
     --scope per-donor \
     --unit snv \
     --model single \
     --dispersion-scope per-donor \
     --min-donor-observations 50 \
     --output donor_snv.tsv

Per-donor options (all require ``--scope per-donor``; passing any of these
explicitly without ``--scope per-donor`` fails closed with exit code **2**):

* ``--scope per-donor``: analyze each donor independently (requires ``--unit``
  and canonical ``donor_id``; standalone legacy tables may use ``sample``
  instead, but a locked bundle may not and a table with both columns is
  rejected)
* ``--unit <snv|feature|peak>``: statistical unit (``peak`` is an alias for
  ``feature``)
* ``--dispersion-scope <per-donor|global>`` (default: ``per-donor``):

  * ``per-donor`` fits ``single`` or ``linear`` nuisance parameters
    independently for each included donor.
  * ``global`` fits one shared dispersion payload across all combined eligible
    donor observations and reuses the returned fit ID and parameters unchanged
    in each donor run.
  * In both modes, effect inference and Benjamini–Hochberg correction are
    performed independently within each donor.

* ``--min-donor-observations <INT>`` (default: **50**, ``>= 1``): exclude
  donors with fewer than this many unique eligible SNVs
  (``eligible_snv_observations`` counts unique eligible SNPs per donor so
  overlapping feature memberships do not inflate eligibility)
* ``--expected-manifest-sha256 <HEX>``: verify the locked bundle manifest
  against an external SHA-256 digest before analysis

Per-donor runs default to ``pseudocount = 1`` and write four artifacts
without overwriting existing files: the result TSV, ``.dispersion.tsv``,
``.qc.tsv``, and ``.provenance.json``.

* Overlapping feature memberships are retained for feature tests and
  dispersion fitting; ``fit_observations`` records the retained fitting row
  count.
* The four ``linear`` nuisance parameters (``linear_d1``, ``linear_d2``,
  ``linear_depth_center``, ``linear_depth_scale``) are hashed into the fit ID
  and echoed identically across fixed-nuisance donor runs, ``.dispersion.tsv``,
  and ``.provenance.json``.
* If the count table contains ``snv_id``, its exact text is retained after
  enforcing a one-to-one mapping with ``(donor, chrom, pos, ref, alt)``; only
  tables without ``snv_id`` receive synthesized ``chrom:pos:ref:alt`` IDs.

Strict Phased Genotype Validation (``--phased``)
------------------------------------------------

In v1.5.0, explicit ``--phased`` validation is enforced consistently across
bulk analysis, eligible per-donor features, and experimental context
calibration:

* **Per-donor SNV analysis (``--scope per-donor --unit snv``)** is always
  unphased; passing ``--phased`` is rejected with exit code **2**.
* **Bulk and per-donor feature analysis with ``--phased``**: after depth
  filtering (and after excluding donors below ``--min-donor-observations`` in
  per-donor mode), WASP2 requires a ``GT`` column whose value is strictly
  ``0|1`` or ``1|0`` at every retained observation.

  * Complete phased sets containing only a single orientation (all ``0|1`` or
    all ``1|0``) are accepted.
  * Missing ``GT``, unphased calls (``0/1`` / ``1/0``), homozygous calls, or
    non-numeric allele strings (such as ``A|G``) fail closed with exit code
    **2** and report the offending donor/locus.
  * Donors excluded below ``--min-donor-observations`` do not invalidate
    eligible donors.

* Per-donor provenance records each included donor's ``requested_phased``,
  ``effective_phased``, and ``fallback_reason`` under ``donors.phasing``.

Single-Cell Analysis (``find-imbalance-sc`` and ``compare-imbalance``)
----------------------------------------------------------------------

Within-group single-cell imbalance:

.. code-block:: bash

   wasp2-analyze find-imbalance-sc \
     allele_counts.h5ad \
     barcode_groups.tsv \
     --sample SAMPLE1 \
     --min 10 \
     --out_file ai_results.tsv

Between-group comparative imbalance:

.. code-block:: bash

   wasp2-analyze compare-imbalance \
     allele_counts.h5ad \
     barcode_groups.tsv \
     --sample SAMPLE1 \
     --groups B_cell --groups T_cell \
     --out_file compare_ai.tsv

Key single-cell analysis rules:

* ``barcode_groups.tsv`` is a headerless two-column TSV: ``BARCODE<TAB>GROUP``.
* ``--sample`` / ``-s`` selects one genotype column (required whenever the
  ``.h5ad`` file contains multiple samples).
* ``--groups`` accepts repeated flags, comma-separated names, or a file with
  one group per line (order preserved, duplicates removed, empty selection
  rejected). Omitting ``--groups`` analyzes all available groups (or all
  pairwise combinations in ``compare-imbalance``).
* ``--phased`` / ``--unphased``: by default, automatic phasing uses phased
  inference whenever all retained heterozygotes for the selected sample are
  phased (``0|1`` or ``1|0``, even a single orientation), and switches to
  unphased with a warning on mixed calls. Explicit ``--phased`` fails closed
  on unphased/missing genotypes; explicit ``--unphased`` always ignores phase.
* ``-z`` / ``--z_cutoff`` / ``--zscore_boundary`` removes SNPs and associated
  regions whose counts exceed the specified floating-point Z-score cutoff
  (default: ``None``; legacy alias ``--zcore_boundary`` is retained).
* ``compare-imbalance`` also supports ``--numeric-policy {centered|original-csv}``
  (default: ``centered``). When omitted, single-marker shared features with
  positive adjusted counts and :math:`\le 65{,}535` combined votes use
  centered differential arithmetic, falling back automatically for
  multi-marker or higher-depth regions. Explicit ``--numeric-policy centered``
  requires one shared marker per feature and fails closed otherwise.

See :doc:`single_cell` for full single-cell workflow documentation.

Defaults and Statistical Contracts
----------------------------------

* **LRT p-values**: both bulk and single-cell routes use a 1-degree-of-freedom
  chi-square likelihood ratio test (asymptotic approximation). :math:`\rho` is
  held at its null-model MLE while maximizing the alternative likelihood over
  :math:`\mu` (profile likelihood; :math:`\rho` is not jointly re-estimated
  under :math:`H_1`).
* **Unphased multi-SNP orientation**: unphased feature likelihoods anchor the
  first SNP to its reference allele and average the two phase orientations
  only for subsequent SNPs.
* **``min_count`` (default 10)**: bulk analysis filters individual SNP
  observations on raw ``ref_count + alt_count`` before feature grouping and
  dispersion fitting. Single-cell imbalance and shared-SNP comparison remove
  SNPs with zero raw counts in a group and then apply ``min_count`` to the
  region's summed raw counts. Pseudocounts do not make ineligible counts pass.
* **``pseudocount`` (default 1)**: added to both ``ref_count`` and
  ``alt_count`` (Laplace-style shrinkage toward :math:`\mu = 0.5`) before
  likelihood fitting; raw output counts exclude pseudocounts.
* **Benjamini–Hochberg FDR**: bulk uses the Rust BH implementation;
  single-cell uses :func:`scipy.stats.false_discovery_control` with
  ``method='bh'``.

See :doc:`/methods/mapping_filter` for the upstream WASP2 mapping-filter
contract.

Outputs
-------

* **Bulk ``find-imbalance``**: region or feature identifier, aggregated
  ``ref_count`` and ``alt_count``, ``mu``, likelihoods, ``pval``, and
  ``fdr_pval``.
* **Single-cell ``find-imbalance-sc``**: one TSV per group
  (default ``ai_results_[GROUP].tsv``) with ``region``, ``num_snps``, ``mu``,
  ``null_ll``, ``alt_ll``, ``pval``, and ``fdr_pval``.
* **Single-cell ``compare-imbalance``**: one TSV per group pair
  (default ``ai_results_[GROUP1]_[GROUP2].tsv``) replacing ``mu`` with
  ``combined_mu``, ``mu1``, and ``mu2``.

Experimental Options
--------------------

Capture-Offset Adjustment (``--capture-offset-mode``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For indel analyses with known allele-capture asymmetry, ``find-imbalance``
provides opt-in capture-offset flags (default ``--capture-offset-mode none``):

* ``--capture-offset-mode <none|sidecar|fixed-eta|fixed-log-eta>``
* ``--capture-offset-file <PATH>``: sidecar TSV supplying per-indel
  ``eta_capture_offset`` (and optional ``se_log_eta``) for ``sidecar`` mode
* ``--capture-offset-value <FLOAT>``: positive :math:`\eta` for ``fixed-eta``
  or :math:`\log(\eta)` for ``fixed-log-eta``

Experimental Context-Aware Beta-Binomial Calibration (``--experimental-context-calibration``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. warning::

   **EXPERIMENTAL — opt-in empirical calibration workflow; standard Beta-Binomial remains the default**

   ``--experimental-context-calibration`` is an opt-in experimental workflow for
   calibrating repeat-tract shorter-allele preference on scoped ``1–20 bp``
   indels (and canonical ``1:1`` SNPs). Default ``wasp2-analyze`` commands
   remain unchanged when this flag is omitted.

When testing high-depth chromatin or DNA assays containing repeat-tract indels,
``wasp2-analyze find-imbalance --experimental-context-calibration`` annotates
each site's sequence repeat architecture from ``--reference <genome.fa>`` and
evaluates a context-centered, predictive-dispersion Beta-Binomial likelihood
ratio test (preserving WASP2's ``mu = mu_REF`` polarity and Benjamini–Hochberg
``fdr_pval``):

* **Mode A — Independent Matched-Control Calibration**
  (``--calibration-mode matched-control --matched-control-counts <gdna_or_input.tsv>``):
  fits hierarchical Empirical-Bayes shrunk stratum null means
  :math:`\hat{\mu}_{0,\mathrm{REF}}(c)` across
  ``(direction x copy_repeat x tract_bin_5 x motif_group)``, ``deff``-adjusted
  control effective sample sizes :math:`N_{\mathrm{eff,ctrl}}`, and Tarone
  Fisher-weighted locus-bootstrap ``UCB95`` control baseline overdispersion
  :math:`\hat{\rho}_{\mathrm{ctrl,UCB95},c}`. Target dispersion
  :math:`\hat{\rho}_{\mathrm{target}}` can be anchored on external canonical
  SNPs via ``--anchor-dispersion-counts <snv_counts.tsv>`` or fitted via
  stratum-centered Beta-Binomial MLE on target observations.
* **Mode B — In-Assay Leave-One-Chromosome-Out Calibration**
  (``--calibration-mode loco-in-assay``):
  for single-sample assays lacking matched genomic DNA or ChIP Input controls,
  estimates stratum baseline shifts and centered dispersion on chromosome
  :math:`k` strictly from chromosomes :math:`\neq k` using symmetric trimmed +
  Huber Empirical-Bayes estimation, with a zero-in-contig-leakage fallback
  guard.
* Pass ``--fixed-family-fdr`` to retain ``< min_count`` hypotheses in the
  Benjamini–Hochberg multiplicity family with ``pval = 1.0`` under
  ``--experimental-context-calibration``.

.. code-block:: bash

   # Mode A: Calibrate against matched genomic DNA or ChIP Input counts
   wasp2-analyze find-imbalance \
     indel_counts.tsv \
     --experimental-context-calibration \
     --reference genome.fa \
     --calibration-mode matched-control \
     --matched-control-counts gdna_indel_counts.tsv \
     --out_file ai_calibrated.tsv

   # Mode B: Cross-fitted Leave-One-Chromosome-Out (LOCO) in-assay calibration
   wasp2-analyze find-imbalance \
     indel_counts.tsv \
     --experimental-context-calibration \
     --reference genome.fa \
     --calibration-mode loco-in-assay \
     --out_file ai_loco.tsv

Every run writes ``<out_prefix>.context_calibration_audit.json`` containing the
experimental banner, fitted stratum parameters, dispersion provenance, and
summary discovery counts. ``--scope per-donor``, explicit
``--numeric-policy centered``, and single-cell commands are rejected
fail-closed with ``--experimental-context-calibration``.

Next Steps
----------

* :doc:`counting` to generate bulk, cohort, or single-cell counts
* :doc:`single_cell` for single-cell barcode and comparison workflows
