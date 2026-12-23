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

## Highlights (v1.5.0)

- **Unified SNV, Indel (`1–20 bp`), and Joint Workflows**: Select `--variants {snv,indel,joint}` across `wasp2-map` and `wasp2-count`, with paired-end `focal-patch-v2` indel capture rescue enabled by default, fail-closed RNA splice-gap (`CIGAR N`) handling, and a strict GRCh38 `.alt`-contig projection guard (`--alt-file` / auto-discovered `<reference>.alt`).
- **Upgraded Beta-Binomial Inference**: `--model single` defaults to centered arithmetic with automatic wide `f64` fallback (`--numeric-policy original-csv` retained for legacy archive replay); `--model linear` enables the bounded endpoint-logit optimizer (`research-linear`) by default; `count-cohort` and `--scope per-donor` support locked donor-local cohort analysis.
- **Hardened Dual-Architecture Containers & HPC Portability**: Multi-stage **Wolfi glibc** OCI images (`linux/amd64` and `linux/arm64`) with CycloneDX SBOMs and strict Trivy release gates (`0 CRITICAL`, `0 HIGH`), Apptainer/Singularity `.sif` support, and a `wasp2[legacy-cpu]` (`polars-lts-cpu`) install path for older non-AVX2 x86-64 HPC nodes.

## Installation

Published packages and container tags may lag behind `dev`. This branch targets
WASP2 `1.5.0`. `dev` contains integrated development work; unmerged
release-candidate fixes require their exact reviewed checkout. Local candidate
changes may not yet be available on GitHub. Follow the
[source installation instructions](https://mcvickerlab.github.io/WASP2/installation.html#development-installation)
and record the source commit when validating a candidate.

### Bioconda

```bash
mamba install --strict-channel-priority -c conda-forge -c bioconda wasp2
```

### PyPI

```bash
pip install wasp2
```

The PyPI package includes the compiled Rust extension (with `research-linear`
enabled by default) and single-cell/H5AD support, but does not install external
tools such as `samtools`, `bcftools`, or `bedtools`; install those separately.

Optional extras:

- **Older non-AVX2 HPC nodes**: `pip install "wasp2[legacy-cpu]" && pip uninstall -y polars && pip install --force-reinstall --no-deps "polars-lts-cpu>=1.0.0,<2.0"` (replaces the AVX2 `polars` wheel with `polars-lts-cpu`)
- **Zarr/Parquet export, PLINK2 PGEN, or CyVCF2**: `pip install "wasp2[export,plink,cyvcf2]"`

### Docker (Wolfi glibc, `linux/amd64` & `linux/arm64`)

Choose an existing tag from the [container registry](https://github.com/mcvickerlab/WASP2/pkgs/container/wasp2)
and replace `PUBLISHED_TAG` below (for example, `1.5.0` once published). A matching source version does not imply a published image.

```bash
docker pull ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-count --help
```

The hardened Wolfi glibc image runs as non-root user `wasp2` and bundles Python 3.13,
HTSlib/Samtools/BCFtools 1.25, `pysam` 0.24.1, BWA 0.7.18, bedtools 2.31.1, and
Bowtie2 2.5.5. See the [container usage guide](https://github.com/mcvickerlab/WASP2/blob/master/docs/CONTAINER_USAGE.md) for bind
mounts, Apptainer/Singularity builds, and CycloneDX SBOM / Trivy verification details.

### Apptainer / Singularity

```bash
apptainer pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
apptainer exec --bind "$PWD":/data wasp2.sif wasp2-count --help

# Or with Singularity:
singularity pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
singularity exec --bind "$PWD":/data wasp2.sif wasp2-count --help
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
> (`--variants snv`, equivalent to `bcftools view -m2 -M2 -v snps`). Both
> counting commands reject `--include-multiallelic`; per-ALT conversion does not
> establish a supported multiallelic imbalance model. For biallelic indels
> (`1–20 bp`) or unified SNV + indel workflows, pass `--variants indel` or
> `--variants joint` with `--reference <genome.fa>`.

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
fit for every included donor; testing and BH correction remain donor-local. Both `single` and `linear` dispersion models are supported (`--model single` is
the default, using centered arithmetic with automatic wide `f64` fallback, and
`--numeric-policy original-csv` for legacy archive replay; `--model linear` uses
the bounded endpoint-logit `research-linear` optimizer enabled by default in
`v1.5.0`). Linear fits record and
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

Phasing checks run after depth filtering. By default, bulk analysis ignores
phase unless `--phased` is passed. Explicit `--phased` accepts complete
`0|1`/`1|0` genotype sets (including a single observed orientation) and fails
closed (exit code 2) on missing GT, unphased `0/1`, homozygous `0|0`/`1|1`, or
non-numeric allele tokens (such as `A|G`). For phased inference, supply phased
heterozygous genotypes; otherwise omit `--phased`.

Valid interior dispersion values are retained without clipping. Exact rho
endpoints and probability-product underflow use documented finite extensions
because archived Python is undefined there.

## Single-Cell ATAC-seq Example

Counting uses a one-column barcode whitelist; analysis uses a separate
two-column barcode-to-group mapping. By default, single-cell analysis selects
phased inference automatically whenever all retained heterozygotes are in
`{"0|1", "1|0"}` (including a single observed orientation), and falls back to
unphased inference with a warning on mixed calls. Explicit `--phased` fails
closed (exit code 2) when required phased heterozygous genotypes are missing or
incompatible, while `--unphased` forces unphased inference.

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
usage, tutorials, and API details, and the
[changelog and v1.4.x → v1.5.0 migration guide](https://mcvickerlab.github.io/WASP2/changelog.html)
for release and upgrade notes.

## Citation

If you use WASP2 in your research, please cite the software metadata in
[CITATION.cff](https://github.com/mcvickerlab/WASP2/blob/master/CITATION.cff)
alongside the original WASP method publication:

> van de Geijn, B., McVicker, G., Gilad, Y., & Pritchard, J. K. (2015).
> WASP: allele-specific software for robust molecular quantitative trait locus discovery.
> *Nature Methods*, 12(11), 1061–1063. https://doi.org/10.1038/nmeth.3582
