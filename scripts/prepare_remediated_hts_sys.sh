#!/usr/bin/env bash
# Prepare a SHA-256-verified remediated hts-sys crate embedding official HTSlib 1.23.3
# strictly for container/release builds without mutating repository Cargo files.
set -euo pipefail

dest="${1:-/opt/wasp2/hts-sys-1.23.3}"
hts_sys_rev="e096295ef9ef85656265199839b26e4de4c1e435"
hts_sys_sha="1ea03d7fe4f70a41329d33d20701b59c3767305e9afe54713fd576fdf4c57736"
htslib_ver="1.23.3"
htslib_sha="c460ffc5b79ea64d4feacd84f7e98968a66c30fbe34e5602f1384f0892f83c23"

work_dir=$(mktemp -d)
trap 'rm -rf "$work_dir"' EXIT
cd "$work_dir"

curl --fail --location --retry 5 --retry-all-errors \
    --output "hts-sys.tar.gz" \
    "https://github.com/rust-bio/hts-sys/archive/${hts_sys_rev}.tar.gz"
printf '%s  %s\n' "$hts_sys_sha" "hts-sys.tar.gz" | sha256sum --check --strict

curl --fail --location --retry 5 --retry-all-errors \
    --output "htslib-${htslib_ver}.tar.bz2" \
    "https://github.com/samtools/htslib/releases/download/${htslib_ver}/htslib-${htslib_ver}.tar.bz2"
printf '%s  %s\n' "$htslib_sha" "htslib-${htslib_ver}.tar.bz2" | sha256sum --check --strict

tar -xzf "hts-sys.tar.gz"
tar -xjf "htslib-${htslib_ver}.tar.bz2"

rm -rf "$dest"
mkdir -p "$(dirname "$dest")"
mv "hts-sys-${hts_sys_rev}" "$dest"
rm -rf "$dest/htslib"
mv "htslib-${htslib_ver}" "$dest/htslib"

test -f "$dest/Cargo.toml"
test -f "$dest/htslib/version.sh"
reported=$("$dest/htslib/version.sh")
if [ "$reported" != "$htslib_ver" ]; then
    echo "Unexpected HTSlib version in remediated hts-sys: $reported (expected $htslib_ver)" >&2
    exit 1
fi
echo "Prepared remediated hts-sys ($hts_sys_rev) with HTSlib $reported at $dest"
