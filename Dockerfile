# syntax=docker/dockerfile:1
# WASP2 Multi-stage Dockerfile
# Builds Rust extension and packages for Nextflow DSL2 modules
# Uses cargo-chef for Rust dependency caching and BuildKit cache mounts

# ============================================================================
# Stage 1: Install cargo-chef
# ============================================================================
FROM rust:1.88-trixie@sha256:f2a17efbe58b00470be6e73dbea79705a789ee20ee8de2dcdaf73c0c6091f1db AS chef
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get upgrade -y \
    && rm -rf /var/lib/apt/lists/* \
    && cargo install cargo-chef --version 0.1.77 --locked
WORKDIR /build

# ============================================================================
# Stage 2: Plan — generate dependency recipe (only depends on Cargo.toml/lock)
# ============================================================================
FROM chef AS planner
COPY scripts/prepare_remediated_hts_sys.sh /tmp/prepare_remediated_hts_sys.sh
RUN bash /tmp/prepare_remediated_hts_sys.sh /opt/wasp2/hts-sys-1.23.3
WORKDIR /build/rust
COPY rust/Cargo.toml rust/Cargo.lock ./
COPY rust/src/ src/
RUN printf '\n[patch.crates-io]\nhts-sys = { path = "/opt/wasp2/hts-sys-1.23.3" }\n' >> /build/rust/Cargo.toml \
    && cargo update --manifest-path /build/rust/Cargo.toml -p hts-sys -p cc \
    && cargo chef prepare --recipe-path /build/recipe.json

# ============================================================================
# Stage 3: Cook + Build — compile deps (cached), then compile source
# ============================================================================
FROM chef AS rust-builder

# Install build dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
    python3-dev \
    python3-pip \
    libclang-dev \
    libbz2-dev \
    liblzma-dev \
    zlib1g-dev \
    pkg-config \
    cmake \
    && rm -rf /var/lib/apt/lists/*

# Install maturin (before source copy so this layer is cached)
RUN pip3 install --break-system-packages --no-cache-dir "maturin==1.14.1"

# Cook dependencies — this layer only rebuilds when Cargo.toml/lock changes
COPY --from=planner /opt/wasp2/hts-sys-1.23.3 /opt/wasp2/hts-sys-1.23.3
WORKDIR /build/rust
COPY --from=planner /build/recipe.json /build/recipe.json
COPY --from=planner /build/rust/Cargo.toml /build/rust/Cargo.lock ./
RUN --mount=type=cache,target=/usr/local/cargo/registry \
    --mount=type=cache,target=/usr/local/cargo/git \
    --mount=type=cache,target=/build/rust/target \
    cargo chef cook --release --locked --recipe-path /build/recipe.json

# Copy full source and build wheel against remediated hts-sys (HTSlib 1.23.3)
WORKDIR /build
COPY rust/ rust/
COPY --from=planner /build/rust/Cargo.toml /build/rust/Cargo.lock /build/rust/
COPY src/ src/
COPY pyproject.toml .
COPY README.md .
COPY LICENSE .

RUN --mount=type=cache,target=/usr/local/cargo/registry \
    --mount=type=cache,target=/usr/local/cargo/git \
    --mount=type=cache,target=/build/rust/target \
    maturin build --release --locked -m rust/Cargo.toml -o /wheels

# ============================================================================
# Stage 4: Patched command-line HTS tools and remediated pysam wheel
# ============================================================================
FROM python:3.13-slim-trixie@sha256:168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7 AS hts-tools-builder
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get upgrade -y \
    && apt-get install -y --no-install-recommends \
    build-essential bzip2 ca-certificates curl pkg-config \
    libbz2-dev liblzma-dev zlib1g-dev libcurl4-openssl-dev libssl-dev \
    libdeflate-dev libncurses-dev libgsl-dev \
    && rm -rf /var/lib/apt/lists/* \
    && pip install --no-cache-dir cython setuptools wheel
COPY scripts/install_bowtie2_release.py /tmp/install_bowtie2_release.py
RUN python3 /tmp/install_bowtie2_release.py /opt/wasp2/bowtie2
COPY scripts/build_hts_tools.sh /tmp/build_hts_tools.sh
RUN bash /tmp/build_hts_tools.sh
COPY scripts/build_remediated_pysam.sh /tmp/build_remediated_pysam.sh
RUN bash /tmp/build_remediated_pysam.sh /opt/wasp2/wheels

# ============================================================================
# Stage 5: Runtime image
# ============================================================================
FROM python:3.13-slim-trixie@sha256:168d3a5d10f2152f8e8d77b6843ac82c22a846cfefeef7afdf9aa630404e82a7

# Version: keep in sync with rust/Cargo.toml (single source of truth)
# Run scripts/check-version-consistency.sh to verify
ARG VERSION=1.5.0
ARG REVISION=unknown

LABEL org.opencontainers.image.source="https://github.com/mcvickerlab/WASP2"
LABEL org.opencontainers.image.description="WASP2: Allele-specific analysis of NGS data with Rust acceleration"
LABEL org.opencontainers.image.licenses="MIT"
LABEL org.opencontainers.image.vendor="mcvickerlab"
LABEL org.opencontainers.image.title="WASP2"
LABEL org.opencontainers.image.version="${VERSION}"
LABEL org.opencontainers.image.revision="${REVISION}"
LABEL maintainer="Jeff Jaureguy <jeffpjaureguy@gmail.com>"

# Install runtime deps + temporary build deps for pybedtools C++ extension
# Combined into one RUN to minimize layers; build tools purged at the end
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get upgrade -y \
    && apt-get install -y --no-install-recommends \
    # PID 1 init for proper signal handling (Nextflow/HPC)
    tini \
    # Bioinformatics tools
    bedtools \
    bwa \
    # Dependencies for the separately built HTS tools
    libbz2-1.0 \
    liblzma5 \
    zlib1g \
    libcurl4t64 \
    libssl3t64 \
    libdeflate0 \
    libncursesw6 \
    libgsl28 \
    libgslcblas0 \
    perl \
    # Procps for ps command (Nextflow needs it)
    procps \
    # Temporary: build tools for pybedtools C++ extension
    g++ \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

COPY --from=hts-tools-builder /opt/wasp2/hts-tools/ /opt/wasp2/hts-tools/
COPY --from=hts-tools-builder /opt/wasp2/native-sources.json /opt/wasp2/native-sources.json
COPY --from=hts-tools-builder /opt/wasp2/bowtie2/ /opt/wasp2/bowtie2/
ENV PATH="/opt/wasp2/bowtie2/bin:/opt/wasp2/hts-tools/bin:${PATH}"
RUN printf '%s\n' /opt/wasp2/hts-tools/lib > /etc/ld.so.conf.d/wasp2-hts.conf \
    && ldconfig

# Copy remediated pysam and wasp2 wheels from builders and install, then purge build tools
COPY --from=hts-tools-builder /opt/wasp2/wheels/*.whl /tmp/
COPY --from=rust-builder /wheels/*.whl /tmp/
RUN --mount=type=cache,target=/root/.cache/pip \
    pip install --no-deps /tmp/pysam-*.whl \
    && for wheel in /tmp/wasp2-*.whl; do pip install "${wheel}[export]" || exit; done \
    && python3 -c 'import pysam.version as v; assert v.__htslib_version__ == "1.24.1" and v.__samtools_version__ == "1.24.1", (v.__htslib_version__, v.__samtools_version__)' \
    # Runtime dependencies do not require pip, setuptools, or vendored build helpers
    # (python -m venv still bootstraps pip on demand from stdlib ensurepip).
    && python3 -m pip uninstall -y setuptools pip \
    && rm -rf /tmp/*.whl \
    && apt-get purge -y --auto-remove g++ zlib1g-dev \
    && rm -rf /var/lib/apt/lists/* \
    && ! command -v g++

WORKDIR /app

# Verify non-Python tools are available (Python tools skipped during build
# because Polars uses AVX2 instructions that fail under QEMU emulation
# on ARM64 CI runners building linux/amd64 images)
RUN samtools --version && bcftools --version && bedtools --version \
    && samtools --version | grep -Fx 'samtools 1.25' \
    && samtools --version | grep -Fx 'Using htslib 1.25' \
    && bcftools --version | grep -Fx 'bcftools 1.25' \
    && bcftools --version | grep -Fx 'Using htslib 1.25' \
    && tabix --version | grep -Fx 'tabix (htslib) 1.25' \
    && bcftools plugin --list | grep -Fx fill-tags

# Create non-root user for security
RUN groupadd -g 1000 wasp2 && \
    useradd -u 1000 -g wasp2 -m -s /sbin/nologin wasp2 && \
    mkdir -p /data && chown wasp2:wasp2 /data

# Switch to non-root user
USER wasp2

# Bundle test data and smoke test for container validation (~300K)
COPY --chown=wasp2:wasp2 tests/shared_data/chr_test.fa \
     tests/shared_data/chr_test.fa.fai \
     tests/shared_data/variants.vcf \
     tests/shared_data/variants.vcf.gz \
     tests/shared_data/variants.vcf.gz.tbi \
     tests/shared_data/annotation.gtf \
     tests/shared_data/regions.bed \
     tests/shared_data/sample1.bam \
     tests/shared_data/sample1.bam.bai \
     /opt/wasp2/test-data/
COPY --chown=wasp2:wasp2 scripts/container_smoke_test.sh \
     scripts/native_sbom.py /opt/wasp2/scripts/

# Prevent Python from writing bytecode and ensure output is unbuffered
ENV WASP2_TEST_EXPORTS=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

# Set working directory for Nextflow
WORKDIR /data

# Health check
HEALTHCHECK --interval=30s --timeout=10s --start-period=5s --retries=3 \
    CMD wasp2-count --version || exit 1

ENTRYPOINT ["tini", "--"]

# Default command
CMD ["wasp2-count", "--help"]
