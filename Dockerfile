# syntax=docker/dockerfile:1
# WASP2 Multi-stage Dockerfile (Wolfi / Chainguard glibc)
# Preserves exact scientific dependency versions (Python 3.13, Rust 1.88, HTSlib/Samtools/BCFtools 1.25,
# pysam 0.24.1 + HTSlib/Samtools 1.24.1, Bowtie2 2.5.5, bedtools 2.31.1, bwa 0.7.18) on glibc
# under unchanged Release security gates (0 CRITICAL, 0 HIGH, no ignore-unfixed).

# ============================================================================
# Stage 1: Install cargo-chef (Wolfi glibc + pinned Rust 1.88)
# ============================================================================
FROM cgr.dev/chainguard/wolfi-base@sha256:349d1adbd25aa286f696c7b98fecf82e61949dffb6bc10f408958125ef678464 AS chef
# RUN includes in-scope build arguments in its cache key. CI uses one UTC
# date for the build and its matching builder scan, including scheduled runs.
ARG DEBIAN_REFRESH
ENV CARGO_BUILD_JOBS=2
RUN apk update && apk upgrade --no-cache \
    && apk add --no-cache \
        rust-1.88 \
        build-base \
        ca-certificates \
        curl \
        bzip2 \
        bash \
    && rustc --version && cargo --version \
    && cargo install cargo-chef --version 0.1.77 --locked
WORKDIR /build

# ============================================================================
# Stage 2: Plan — generate dependency recipe
# ============================================================================
FROM chef AS planner
RUN apk add --no-cache coreutils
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
RUN apk update && apk add --no-cache \
    python-3.13 \
    python-3.13-dev \
    py3.13-pip \
    clang \
    bzip2-dev \
    xz-dev \
    zlib-dev \
    pkgconf \
    cmake \
    && ln -sf /usr/bin/python3.13 /usr/local/bin/python3 \
    && ln -sf /usr/bin/python3.13 /usr/local/bin/python \
    && libclang_so=$(find /usr/lib -maxdepth 3 \( -type f -o -type l \) -name 'libclang.so*' | sort | head -n 1) \
    && test -n "$libclang_so" \
    && test -r "$libclang_so" \
    && libclang_dir=$(dirname "$libclang_so") \
    && test -d "$libclang_dir" \
    && mkdir -p /opt/wasp2 \
    && ln -sfn "$libclang_dir" /opt/wasp2/libclang \
    && ls /opt/wasp2/libclang/libclang.so* >/dev/null
ENV LIBCLANG_PATH=/opt/wasp2/libclang

RUN python3 -m pip install --break-system-packages --no-cache-dir "maturin==1.14.1"

COPY --from=planner /opt/wasp2/hts-sys-1.23.3 /opt/wasp2/hts-sys-1.23.3
WORKDIR /build/rust
COPY --from=planner /build/recipe.json /build/recipe.json
COPY --from=planner /build/rust/Cargo.toml /build/rust/Cargo.lock ./
RUN --mount=type=cache,target=/usr/local/cargo/registry \
    --mount=type=cache,target=/usr/local/cargo/git \
    --mount=type=cache,target=/build/rust/target \
    cargo chef cook --release --locked --recipe-path /build/recipe.json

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
# Stage 4: Patched command-line HTS/bio tools and remediated pysam wheel
# ============================================================================
FROM cgr.dev/chainguard/wolfi-base@sha256:349d1adbd25aa286f696c7b98fecf82e61949dffb6bc10f408958125ef678464 AS hts-tools-builder
ARG DEBIAN_REFRESH
ENV MAKE_JOBS=2
RUN apk update && apk upgrade --no-cache \
    && apk add --no-cache \
        python-3.13 \
        python-3.13-dev \
        py3.13-pip \
        build-base \
        bzip2 \
        ca-certificates \
        curl \
        pkgconf \
        bzip2-dev \
        xz-dev \
        zlib-dev \
        curl-dev \
        openssl-dev \
        libdeflate-dev \
        ncurses-dev \
        gsl-dev \
        bash \
        unzip \
        coreutils \
        grep \
        autoconf \
        automake \
        posix-libc-utils \
    && ln -sf /usr/bin/python3.13 /usr/local/bin/python3 \
    && ln -sf /usr/bin/python3.13 /usr/local/bin/python \
    && python3 -m pip install --break-system-packages --no-cache-dir cython setuptools wheel
COPY scripts/install_bowtie2_release.py /tmp/install_bowtie2_release.py
RUN python3 /tmp/install_bowtie2_release.py /opt/wasp2/bowtie2
COPY scripts/build_hts_tools.sh /tmp/build_hts_tools.sh
RUN bash /tmp/build_hts_tools.sh
COPY scripts/build_bio_tools.sh /tmp/build_bio_tools.sh
RUN bash /tmp/build_bio_tools.sh
COPY scripts/build_remediated_pysam.sh /tmp/build_remediated_pysam.sh
RUN bash /tmp/build_remediated_pysam.sh /opt/wasp2/wheels

# ============================================================================
# Stage 5: Runtime image (Wolfi glibc minimal)
# ============================================================================
FROM cgr.dev/chainguard/wolfi-base@sha256:349d1adbd25aa286f696c7b98fecf82e61949dffb6bc10f408958125ef678464

# Version: keep in sync with rust/Cargo.toml (single source of truth)
# Run scripts/check-version-consistency.sh to verify
ARG VERSION=1.5.0
ARG REVISION=unknown
ARG DEBIAN_REFRESH

LABEL org.opencontainers.image.source="https://github.com/mcvickerlab/WASP2"
LABEL org.opencontainers.image.description="WASP2: Allele-specific analysis of NGS data with Rust acceleration"
LABEL org.opencontainers.image.licenses="MIT"
LABEL org.opencontainers.image.vendor="mcvickerlab"
LABEL org.opencontainers.image.title="WASP2"
LABEL org.opencontainers.image.version="${VERSION}"
LABEL org.opencontainers.image.revision="${REVISION}"
LABEL maintainer="Jeff Jaureguy <jeffpjaureguy@gmail.com>"

# Install permanent runtime dependencies only
RUN apk update && apk upgrade --no-cache \
    && apk add --no-cache \
        python-3.13 \
        tini \
        libbz2-1 \
        xz \
        zlib \
        libcurl-openssl4 \
        libdeflate-libs \
        ncurses \
        gsl \
        perl \
        procps \
        libstdc++ \
        bash \
        shadow \
    && mkdir -p /usr/local/bin \
    && ln -sf /usr/bin/python3.13 /usr/local/bin/python3 \
    && ln -sf /usr/bin/python3.13 /usr/local/bin/python

COPY --from=hts-tools-builder /opt/wasp2/hts-tools/ /opt/wasp2/hts-tools/
COPY --from=hts-tools-builder /opt/wasp2/native-sources.json /opt/wasp2/native-sources.json
COPY --from=hts-tools-builder /opt/wasp2/bowtie2/ /opt/wasp2/bowtie2/
ENV PATH="/opt/wasp2/bowtie2/bin:/opt/wasp2/hts-tools/bin:/usr/local/bin:${PATH}"
RUN printf '%s\n' /opt/wasp2/hts-tools/lib > /etc/ld.so.conf.d/wasp2-hts.conf \
    && ldconfig

# Install remediated pysam and wasp2 wheels with temporary build tools in a single layer
COPY --from=hts-tools-builder /opt/wasp2/wheels/*.whl /tmp/
COPY --from=rust-builder /wheels/*.whl /tmp/
RUN --mount=type=cache,target=/root/.cache/pip \
    apk add --no-cache build-base zlib-dev python-3.13-dev py3.13-pip \
    && python3 -m pip install --break-system-packages --no-deps /tmp/pysam-*.whl \
    && for wheel in /tmp/wasp2-*.whl; do CFLAGS="-std=gnu17" python3 -m pip install --break-system-packages "${wheel}[export]" || exit; done \
    && python3 -c 'import pysam.version as v; assert v.__htslib_version__ == "1.24.1" and v.__samtools_version__ == "1.24.1", (v.__htslib_version__, v.__samtools_version__)' \
    && { python3 -m pip uninstall --break-system-packages -y setuptools pip || true; } \
    && rm -rf /tmp/*.whl \
    && apk del --no-cache build-base zlib-dev python-3.13-dev py3.13-pip \
    && ! command -v g++

WORKDIR /app

RUN samtools --version && bcftools --version && bedtools --version \
    && samtools --version | grep -Fx 'samtools 1.25' \
    && samtools --version | grep -Fx 'Using htslib 1.25' \
    && bcftools --version | grep -Fx 'bcftools 1.25' \
    && bcftools --version | grep -Fx 'Using htslib 1.25' \
    && tabix --version | grep -Fx 'tabix (htslib) 1.25' \
    && bcftools plugin --list | grep -Fx fill-tags \
    && bedtools --version | grep -F 'v2.31.1' \
    && (bwa 2>&1 || true) | grep -F 'Version: 0.7.18'

RUN groupadd -g 1000 wasp2 && \
    useradd -u 1000 -g wasp2 -m -s /sbin/nologin wasp2 && \
    mkdir -p /data && chown wasp2:wasp2 /data

USER wasp2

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

ENV WASP2_TEST_EXPORTS=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /data

HEALTHCHECK --interval=30s --timeout=10s --start-period=5s --retries=3 \
    CMD wasp2-count --version || exit 1

ENTRYPOINT ["tini", "--"]
CMD ["wasp2-count", "--help"]
