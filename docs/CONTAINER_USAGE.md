# WASP2 Container Usage

WASP2 publishes a hardened, multi-stage **Wolfi glibc** (`cgr.dev/chainguard/wolfi-base`)
OCI container image to GitHub Container Registry (`ghcr.io/mcvickerlab/wasp2`)
for both **`linux/amd64`** and **`linux/arm64`**.

Choose an existing tag from the
[container registry](https://github.com/mcvickerlab/WASP2/pkgs/container/wasp2)
and replace `PUBLISHED_TAG` below (for example, `1.5.0` once published).
Development source versions do not guarantee that a matching image tag has been
published.

## Image Contents and Pinned Tool Versions

The runtime image runs as the unprivileged `wasp2` user (UID/GID `1000`) with
`tini` as PID 1, `/data` as the default working directory, and temporary build
compilers stripped from the final layer.

> **Platform & CPU notes:**
> - **macOS:** Run the Docker image via Docker Desktop, OrbStack, or Colima
>   (`linux/arm64` runs natively on Apple Silicon). Apptainer/Singularity is
>   Linux-only and requires a Linux host or VM.
> - **Older non-AVX2 x86-64 HPC nodes:** The container bundles the standard
>   `polars` wheel, which requires AVX2/BMI2 on `linux/amd64`. On older
>   non-AVX2 x86-64 compute nodes (e.g., Intel Ivy Bridge), use the
>   `wasp2[legacy-cpu]` Python installation path (`polars-lts-cpu`) instead.

| Component | Pinned Version | Notes |
| --- | --- | --- |
| Base OS | Wolfi glibc (`cgr.dev/chainguard/wolfi-base`) | Digest-pinned multi-stage build, `linux/amd64` + `linux/arm64` |
| Python | `3.13` | Includes `wasp2[export]` (`zarr`, `pyarrow`, `anndata`) |
| WASP2 Rust extension | `1.5.0` (built with Rust `1.88`) | Default features include `research-linear` bounded linear dispersion |
| `pysam` | `0.24.1` | Built with SHA-256-verified HTSlib `1.24.1` and Samtools `1.24.1` |
| HTSlib (`tabix`, `bgzip`) | `1.25` | Built from SHA-256-verified source (`/opt/wasp2/hts-tools`) |
| Samtools | `1.25` | Built against HTSlib `1.25` (`/opt/wasp2/hts-tools`) |
| BCFtools | `1.25` | Built with plugins (including `fill-tags`) and GSL (`/opt/wasp2/hts-tools`) |
| BWA | `0.7.18` | Built from SHA-256-verified source (`/opt/wasp2/hts-tools`) |
| bedtools | `2.31.1` | Built from SHA-256-verified source (`/opt/wasp2/hts-tools`) |
| Bowtie2 | `2.5.5` | SHA-256-verified native `x86_64`/`aarch64` release (`/opt/wasp2/bowtie2`) |

The image also bundles verification fixtures and scripts under `/opt/wasp2/`
(`/opt/wasp2/scripts/container_smoke_test.sh`, `/opt/wasp2/scripts/native_sbom.py`,
and `/opt/wasp2/native-sources.json`).

## Docker

### Pull and Verify

```bash
docker pull ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG

docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-map --help
docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-count --help
docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG wasp2-analyze --help

# Verify extension version and default research-linear support
docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  python3 -c "import wasp2, wasp2_rust; print(wasp2.__version__, wasp2_rust.research_linear_enabled())"

# Run the bundled end-to-end smoke test inside the container
docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  /opt/wasp2/scripts/container_smoke_test.sh
```

### Bind Mounts and Non-Root Execution

The container executes as non-root user `wasp2` (UID `1000`, GID `1000`). Mount
your local working directory to `/data`. On Linux hosts where your UID/GID
differs from `1000:1000`, pass `--user "$(id -u):$(id -g)"` so output files are
owned by your host user:

```bash
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -v "$PWD":/data \
  ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  wasp2-count count-variants /data/sample.bam /data/variants.vcf.gz \
  --samples sample1 \
  --out_file /data/counts.tsv
```

## Apptainer / Singularity (HPC)

For HPC clusters without Docker daemon access, pull a SIF image directly from
GHCR or build from `Singularity.def`:

### Pull Directly from GHCR

With Apptainer:

```bash
apptainer pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
apptainer exec wasp2.sif wasp2-count --help
```

Or with Singularity:

```bash
singularity pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG
singularity exec wasp2.sif wasp2-count --help
```

Release tags also attach a prebuilt, attested `wasp2_<VERSION>.sif` artifact to
the GitHub Release alongside `SHA256SUMS`. Note that the GitHub Release `.sif`
artifact is built for **`linux/amd64` only**; on `linux/arm64` HPC hosts, pull
directly from the multi-architecture GHCR image via
`apptainer pull wasp2.sif docker://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG` or
build locally from `Singularity.def`.

### Build Locally from `Singularity.def`

The repository includes `Singularity.def` (referencing
`ghcr.io/mcvickerlab/wasp2:1.5.0`) with `%help`, `%environment`, `%runscript`,
and `%test` sections:

```bash
apptainer build wasp2.sif Singularity.def
apptainer test wasp2.sif
```

Or with Singularity:

```bash
singularity build wasp2.sif Singularity.def
singularity test wasp2.sif
```

### HPC Bind Mounts and Execution

Apptainer/Singularity runs as your host user automatically. Bind your data and
reference directories explicitly with `--bind` (`-B`):

```bash
apptainer exec \
  --bind "$PWD":/data \
  --bind /path/to/references:/refs:ro \
  wasp2.sif \
  wasp2-count count-variants /data/filtered.bam /data/variants.vcf.gz \
  --samples sample1 \
  --region /refs/genes.gtf \
  --out_file /data/counts.tsv
```

## End-to-End Workflow Examples

### Mapping (`make-reads` -> realign -> `filter-remapped`)

```bash
# 1. Generate allele-swapped reads (SNV default; add --variants joint --reference ...
#    --fastq-r1 ... --fastq-r2 ... for unified SNV + indel remapping)
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/data \
  ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  wasp2-map make-reads /data/sample.bam /data/variants.vcf.gz \
  --samples sample1 \
  --out_dir /data/remap_dir
```

Realign the swapped FASTQs using the same aligner, version, reference, and
parameters used for the original BAM (the container bundles `bwa 0.7.18`,
`bowtie2 2.5.5`, and `samtools 1.25`), then filter:

```bash
# 2. Filter remapped alignments
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/data \
  ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  wasp2-map filter-remapped /data/remapped.bam \
  --wasp_data_json /data/remap_dir/sample_wasp_data_files.json \
  --out_bam /data/filtered.bam
```

### Counting and Analysis

```bash
# 3. Count alleles
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/data \
  ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  wasp2-count count-variants /data/filtered.bam /data/variants.vcf.gz \
  --samples sample1 \
  --region /data/genes.gtf \
  --out_file /data/counts.tsv

# 4. Test for allelic imbalance
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD":/data \
  ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  wasp2-analyze find-imbalance /data/counts.tsv \
  --out_file /data/ai_results.tsv
```

## Supply-Chain Verification and Security Gates

Every release container build enforces the following controls before publication:

- **Strict Trivy vulnerability gates**: Both the build stage (`rust-builder`)
  and final runtime image are scanned on `linux/amd64` and `linux/arm64` with
  Trivy configured at `CRITICAL,HIGH` severity and `exit-code: 1` (**0 CRITICAL**
  and **0 HIGH** findings permitted; unfixed vulnerabilities are not ignored).
- **CycloneDX SBOMs and native library provenance**: Per-architecture CycloneDX
  JSON SBOMs (`container-amd64.cdx.json`, `container-arm64.cdx.json`) are
  generated, merged with SHA-256-verified native source metadata from
  `/opt/wasp2/native-sources.json` and runtime `hts_version()` probes via
  `scripts/native_sbom.py`, validated against minimum native security baselines,
  and attested to the published GHCR digests.
- **Provenance attestations and checksums**: Published OCI digests, Singularity
  SIF artifacts, and SBOMs carry GitHub build provenance attestations and are
  recorded in GitHub Release `SHA256SUMS`.

Inspect OCI provenance labels or verify attestations locally:

```bash
# Check image version and source commit labels
docker inspect --format \
  'version={{ index .Config.Labels "org.opencontainers.image.version" }} revision={{ index .Config.Labels "org.opencontainers.image.revision" }}' \
  ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG

# Inspect the bundled native source manifest
docker run --rm ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  cat /opt/wasp2/native-sources.json

# Verify GitHub build provenance attestation (requires GitHub CLI `gh`)
gh attestation verify oci://ghcr.io/mcvickerlab/wasp2:PUBLISHED_TAG \
  --repo mcvickerlab/WASP2
```
