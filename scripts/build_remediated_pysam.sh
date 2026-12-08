#!/usr/bin/env bash
# Build a SHA-256-verified pysam 0.24.1 wheel embedding official HTSlib 1.24.1 and
# Samtools 1.24.1 via pysam's own v0.24.1 importer for container security baselines.
set -euo pipefail

wheel_dir="${1:-/opt/wasp2/wheels}"
mkdir -p "$wheel_dir"

pysam_url="https://files.pythonhosted.org/packages/01/d0/e9271669f97ce454d1aa97f9ce0d3e84376295f352ad6c5d2c3998e38f66/pysam-0.24.1.tar.gz"
pysam_sha="90f612afccdb454d2447ecb5229266c6e7f991093deed4ed0a791db01f7fc994"

htslib_ver="1.24.1"
htslib_sha="0fa28b8a5395b3ce489d24c79697d81ceb93534907e17b92bb8a5306bebcdeb5"

samtools_ver="1.24.1"
samtools_sha="e15a04296c979f8a08690e80465fa804c134e7bb7fc7b7ec12996ffe08cd4cf7"

import_py_url="https://raw.githubusercontent.com/pysam-developers/pysam/v0.24.1/devtools/import.py"
import_py_sha="70aaf1b393df2236657ba39f7f6d31b66edff22819e8635f97328ab7f6c16034"

pysam_c_url="https://raw.githubusercontent.com/pysam-developers/pysam/v0.24.1/import/pysam.c"
pysam_c_sha="9a97f1b53c8b30acd1384177f6f7ec679536aefb465b527523317869ef6a5146"

pysam_h_url="https://raw.githubusercontent.com/pysam-developers/pysam/v0.24.1/import/pysam.h"
pysam_h_sha="9a6b14a92e67ffa59c62b5d74cd51b5716ce850cbbf167943f710743741c41d0"

work_dir=$(mktemp -d)
trap 'rm -rf "$work_dir"' EXIT
cd "$work_dir"

curl --fail --location --retry 5 --retry-all-errors --output pysam-0.24.1.tar.gz "$pysam_url"
printf '%s  %s\n' "$pysam_sha" "pysam-0.24.1.tar.gz" | sha256sum --check --strict

curl --fail --location --retry 5 --retry-all-errors \
    --output "htslib-${htslib_ver}.tar.bz2" \
    "https://github.com/samtools/htslib/releases/download/${htslib_ver}/htslib-${htslib_ver}.tar.bz2"
printf '%s  %s\n' "$htslib_sha" "htslib-${htslib_ver}.tar.bz2" | sha256sum --check --strict

curl --fail --location --retry 5 --retry-all-errors \
    --output "samtools-${samtools_ver}.tar.bz2" \
    "https://github.com/samtools/samtools/releases/download/${samtools_ver}/samtools-${samtools_ver}.tar.bz2"
printf '%s  %s\n' "$samtools_sha" "samtools-${samtools_ver}.tar.bz2" | sha256sum --check --strict

tar -xzf pysam-0.24.1.tar.gz
tar -xjf "htslib-${htslib_ver}.tar.bz2"
tar -xjf "samtools-${samtools_ver}.tar.bz2"

cd pysam-0.24.1
mkdir -p devtools import
curl --fail --location --retry 5 --retry-all-errors --output devtools/import.py "$import_py_url"
printf '%s  %s\n' "$import_py_sha" "devtools/import.py" | sha256sum --check --strict
curl --fail --location --retry 5 --retry-all-errors --output import/pysam.c "$pysam_c_url"
printf '%s  %s\n' "$pysam_c_sha" "import/pysam.c" | sha256sum --check --strict
curl --fail --location --retry 5 --retry-all-errors --output import/pysam.h "$pysam_h_url"
printf '%s  %s\n' "$pysam_h_sha" "import/pysam.h" | sha256sum --check --strict

rm -rf htslib samtools
python3 devtools/import.py htslib "../htslib-${htslib_ver}"
python3 devtools/import.py samtools "../samtools-${samtools_ver}"

grep -Fx '__htslib_version__ = "1.24.1"' pysam/version.py
grep -Fx '__samtools_version__ = "1.24.1"' pysam/version.py

pip wheel --no-build-isolation --no-deps --wheel-dir "$wheel_dir" .
ls -lh "$wheel_dir"/pysam-0.24.1-*.whl
