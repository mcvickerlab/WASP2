#!/usr/bin/env bash
# Build SHA-256-verified bedtools (2.31.1) and bwa (0.7.18) matching the Debian Trixie
# scientific dependency versions and record their provenance in /opt/wasp2/native-sources.json.
set -euo pipefail

prefix=/opt/wasp2/hts-tools
work_dir=$(mktemp -d)
trap 'rm -rf "$work_dir"' EXIT
cd "$work_dir"

bedtools_ver="2.31.1"
bedtools_url="https://github.com/arq5x/bedtools2/releases/download/v${bedtools_ver}/bedtools-${bedtools_ver}.tar.gz"
bedtools_sha="fc7e660c2279b1e008b80aca0165a4a157daf4994d08a533ee925d73ce732b97"

bwa_ver="0.7.18"
bwa_url="https://github.com/lh3/bwa/archive/refs/tags/v${bwa_ver}.tar.gz"
bwa_sha="194788087f7b9a77c0114aa481b2ef21439f6abab72488c83917302e8d0e7870"

curl --fail --location --retry 5 --retry-all-errors --output "bedtools-${bedtools_ver}.tar.gz" "$bedtools_url"
printf '%s  %s\n' "$bedtools_sha" "bedtools-${bedtools_ver}.tar.gz" | sha256sum --check --strict

curl --fail --location --retry 5 --retry-all-errors --output "bwa-${bwa_ver}.tar.gz" "$bwa_url"
printf '%s  %s\n' "$bwa_sha" "bwa-${bwa_ver}.tar.gz" | sha256sum --check --strict

tar -xzf "bedtools-${bedtools_ver}.tar.gz"
tar -xzf "bwa-${bwa_ver}.tar.gz"

jobs="${MAKE_JOBS:-2}"

(
    cd bedtools2
    make -j "$jobs"
    install -m 755 bin/bedtools "$prefix/bin/bedtools"
    mkdir -p "$prefix/share/licenses/bedtools"
    install -m 644 LICENSE "$prefix/share/licenses/bedtools/LICENSE"
)

(
    cd "bwa-${bwa_ver}"
    make -j "$jobs"
    install -m 755 bwa "$prefix/bin/bwa"
    mkdir -p "$prefix/share/licenses/bwa"
    install -m 644 COPYING "$prefix/share/licenses/bwa/COPYING"
)

python3 - "$bedtools_ver" "$bedtools_sha" "$bedtools_url" "$bwa_ver" "$bwa_sha" "$bwa_url" <<'PY'
import json
import sys
from pathlib import Path

bt_ver, bt_sha, bt_url, bwa_ver, bwa_sha, bwa_url = sys.argv[1:]
manifest = Path("/opt/wasp2/native-sources.json")
doc = json.loads(manifest.read_text())
existing = [c for c in doc.get("components", []) if c.get("name") not in {"bedtools", "bwa"}]
existing.extend([
    {"name": "bedtools", "version": bt_ver, "sha256": bt_sha, "url": bt_url},
    {"name": "bwa", "version": bwa_ver, "sha256": bwa_sha, "url": bwa_url},
])
manifest.write_text(json.dumps({"components": existing}, indent=2) + "\n")
PY

"$prefix/bin/bedtools" --version | grep -F "v${bedtools_ver}"
("$prefix/bin/bwa" 2>&1 || true) | grep -F "Version: ${bwa_ver}"
