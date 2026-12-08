<p align="center">
  <img src="https://raw.githubusercontent.com/mcvickerlab/WASP2/master/docs/source/_static/banner.svg" alt="WASP2 - Allele-Specific Analysis Pipeline" width="100%">
</p>

<p align="center">
  <a href="https://pypi.org/project/wasp2/">
    <img src="https://img.shields.io/pypi/v/wasp2" alt="PyPI">
  </a>
  <a href="https://bioconda.github.io/recipes/wasp2/README.html">
    <img src="https://img.shields.io/conda/vn/bioconda/wasp2" alt="Bioconda">
  </a>
  <a href="https://github.com/mcvickerlab/WASP2/actions/workflows/ci.yml">
    <img src="https://github.com/mcvickerlab/WASP2/actions/workflows/ci.yml/badge.svg" alt="CI">
  </a>
  <a href="https://mcvickerlab.github.io/WASP2/">
    <img src="https://img.shields.io/badge/docs-GitHub%20Pages-blue" alt="Documentation">
  </a>
</p>

## Installation

Published packages and container tags may lag behind `dev`. This branch targets
the unreleased 1.5.0 version. `dev` contains integrated development work;
unmerged release-candidate fixes require their exact reviewed checkout. Local
candidate changes may not yet be available on GitHub. Follow the
[source installation instructions](https://github.com/mcvickerlab/WASP2/blob/dev/docs/source/installation.rst#development-installation)
and record the source commit when validating a candidate.

### Bioconda

```bash
mamba install -c conda-forge -c bioconda wasp2
```

### PyPI

```bash
pip install wasp2
```

The PyPI package does not install external tools such as `samtools`,
`bcftools`, or `bedtools`; install those separately.

### Docker

Choose an existing tag from the [container registry](https://github.com/mcvickerlab/WASP2/pkgs/container/wasp2)
and replace `PUBLISHED_TAG` below. A matching source version does not imply a published image.

```bash
docker pull ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-count --help
```

### Singularity/Apptainer

```bash
singularity pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
singularity exec wasp2.sif wasp2-count --help
```

## CLI Tools

WASP2 installs three command-line entry points:

- `wasp2-map`
- `wasp2-count`
- `wasp2-analyze`

The Python CLI coordinates compiled Rust counting and bulk statistical inference.
Single-cell counting uses Rust; single-cell imbalance and differential inference
use Python/SciPy with shared Rust numerical primitives for historical
compatibility. A Python command entry point does not change which backend
performs the calculations.

## Quick Start

> **Variant selection:** the standard workflow uses biallelic SNVs. Ensure the
> VCF and BAM use the same reference and chromosome names. To select these sites:
>
> ```bash
> bcftools view -m2 -M2 -v snps input.vcf.gz -Oz -o input.snvs.vcf.gz
> bcftools index -t input.snvs.vcf.gz
> ```
>
> Splitting multiallelic records beforehand changes which sites pass this filter;
> choose that preprocessing explicitly rather than treating it as equivalent.
>
> Bulk and single-cell counting require **biallelic SNVs** by default
> (equivalent to `bcftools view -m2 -M2 -v snps`). Both counting commands reject
> `--include-multiallelic`; per-ALT conversion does not establish a supported
> multiallelic imbalance model. Bulk indel counting is a separate opt-in extension.

### 1. Correct mapping bias

```bash
wasp2-map make-reads input.bam variants.vcf.gz -s sample1 -o remap_dir

# Realign remap_dir/*_swapped_alleles_r1.fq and r2.fq with the same aligner
# and settings used for the original BAM, then:

wasp2-map filter-remapped remapped.bam \
  -j remap_dir/input_wasp_data_files.json \
  -o filtered.bam
```

### 2. Count alleles

```bash
wasp2-count count-variants filtered.bam variants.vcf.gz -s sample1 -o counts.tsv
```

For a bulk cohort, use one final indexed BAM per donor and map donor identifiers
to VCF sample names explicitly:

```text
donor_id	vcf_sample	bam
donor1	VCF_sample_1	/path/to/donor1.bam
donor2	VCF_sample_2	/path/to/donor2.bam
```

```bash
wasp2-count count-cohort donors.tsv variants.vcf.gz cohort_counts \
  --unit snv --regions atac_peaks.bed
```

This creates a new locked directory containing `counts.tsv.gz`, normalized
`donors.tsv`, and `count_manifest.json`. In SNV mode, regions restrict included
sites but do not combine their tests. Use `--unit feature --regions peaks.bed`
to retain peak identifiers for feature-level analysis.

### 3. Test for imbalance

```bash
wasp2-analyze find-imbalance counts.tsv -o ai_results.tsv
```

### Donor-local cohort analysis

Analyze the locked count directory (or its `count_manifest.json` or
`counts.tsv.gz`) with an explicit unit. SNV analysis rejects `--phased` and tests
each variant independently within each donor:

```bash
wasp2-analyze find-imbalance cohort_counts \
  --scope per-donor --unit snv --min-donor-observations 50 \
  -o atac_snv_results.tsv
```

`--dispersion-scope per-donor` is the default. `--dispersion-scope global`
fits one nuisance model over retained eligible donor-feature-SNV observations and reuses that exact
fit for every included donor; testing and BH correction remain donor-local. Both
`single` and `linear` dispersion models are supported. Linear fits record and
reuse `linear_d1`, `linear_d2`, `linear_depth_center`, and
`linear_depth_scale` together.
New fits preserve the original adjusted-depth coefficients: `linear_depth_center`
is `-2 * pseudocount` and `linear_depth_scale` is 1. This avoids rounding from
converting the predictor to mean/std coordinates. Existing fixed parameter sets
continue to use their supplied center and scale.

Allelic-proportion fitting follows archived Python bounded Brent defaults for
SNP, phased, and unphased bulk tests. An unphased region whose first retained SNP
has equal reference and alternate counts has a symmetric likelihood: `mu` and
`1 - mu` are equally likely. Numerical libraries may select opposite optima;
the reported direction is not identifiable in that case.

Feature analysis preserves one SNV in every overlapping feature. `peak` remains
an alias for `feature`:

```bash
wasp2-count count-cohort donors.tsv variants.vcf.gz feature_counts \
  --unit feature --regions peaks.bed

wasp2-analyze find-imbalance feature_counts \
  --scope per-donor --unit feature --model linear --phased \
  -o atac_feature_results.tsv
```

The donor-local route defaults to pseudocount 1. It writes
`atac_feature_results.tsv`, `atac_feature_results.dispersion.tsv`,
`atac_feature_results.qc.tsv`, and `atac_feature_results.provenance.json` and
refuses to overwrite any of them. For standalone legacy count tables only,
`sample` is accepted and normalized to `donor_id`; providing both columns is an
error. Use `--expected-manifest-sha256` to require an externally trusted locked
bundle manifest. An input `snv_id` is preserved exactly after validating its
donor and allele identity; coordinate-based IDs are synthesized only when the
column is absent. Dispersion and provenance metadata report optimizer status
only when Rust provides it; `parameters_returned` does not assert convergence.

Phasing checks run after depth filtering. Missing GT, identical GT tokens, or
absence of numeric `0|1`/`1|0` genotypes selects unphased inference. Otherwise,
every retained GT must have a numeric first allele: mixed `0|0`/`1|1` tokens
follow archived Python's first-allele behavior, while malformed mixed tokens
(such as `0/1` or `A|G`) raise an error. For phased inference, prepare a table of
truly phased heterozygous SNPs; otherwise omit `--phased`.

Valid interior dispersion values are retained without clipping. Exact rho
endpoints and probability-product underflow use documented finite extensions
because archived Python is undefined there.

## Single-Cell ATAC-seq Example

Counting uses a one-column barcode whitelist; analysis uses a separate
two-column barcode-to-group mapping. Single-cell phased inference is selected
only when the retained genotype set is exactly `{0|1, 1|0}`. Mixed phasing
or a single observed orientation selects unphased inference with a warning,
including when `--phased` was requested.

```bash
wasp2-count count-variants-sc \
  sc_atac.bam \
  variants.vcf.gz \
  barcodes.tsv \
  --samples sample1 \
  --feature peaks.bed \
  --out_file allele_counts.h5ad

wasp2-analyze find-imbalance-sc \
  allele_counts.h5ad \
  barcode_groups.tsv \
  --sample sample1 \
  -o ai_results.tsv
```

See the [documentation](https://mcvickerlab.github.io/WASP2/) for complete
usage, tutorials, and API details.
