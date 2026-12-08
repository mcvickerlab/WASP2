"""Install the pinned upstream Bowtie2 release for a native Linux build runner."""

import argparse
import errno
import hashlib
import json
import os
import platform
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path
from urllib.request import urlopen

VERSION = "2.5.5"
CHECKSUMS = {
    "x86_64": "38472e806f56ed23d32cbe7a7fe1b7260680f892647aa78c2f6882f8f272a026",
    "aarch64": "d6fd63a46b92308aca32ddcc562f3e7897303ab48656693972a2543bffa07fcc",
}
WRAPPERS = ("bowtie2", "bowtie2-build", "bowtie2-inspect")
TOOLS = WRAPPERS + tuple(
    f"bowtie2-{role}-{size}" for role in ("align", "build", "inspect") for size in ("s", "l")
)


def release_url(arch):
    name = f"bowtie2-{VERSION}-linux-{arch}.zip"
    return f"https://github.com/BenLangmead/bowtie2/releases/download/v{VERSION}/{name}"


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            sha.update(block)
    return sha.hexdigest()


def extract_release(archive, prefix, arch):
    expected = CHECKSUMS[arch]
    if digest(archive) != expected:
        raise ValueError(f"Invalid {arch} Bowtie2 release digest")
    name = f"bowtie2-{VERSION}-linux-{arch}"
    binaries = prefix / "bin"
    licenses = prefix / "share/licenses/bowtie2"
    binaries.mkdir(parents=True)
    licenses.mkdir(parents=True)
    with zipfile.ZipFile(archive) as source:
        for member in (*TOOLS, "LICENSE", "AUTHORS"):
            target = (binaries if member in TOOLS else licenses) / member
            with source.open(f"{name}/{member}") as src, target.open("xb") as dst:
                shutil.copyfileobj(src, dst)
            if member in TOOLS:
                target.chmod(0o755)
    meta = {"name": "bowtie2", "version": VERSION, "sha256": expected, "url": release_url(arch)}
    (prefix / "distribution.json").write_text(json.dumps(meta, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--archive", type=Path, help="Use an already downloaded release ZIP")
    args = parser.parse_args()
    arch = platform.machine()
    if platform.system() != "Linux" or arch not in CHECKSUMS:
        parser.error("a native Linux x86_64 or aarch64 runner is required")
    prefix = args.prefix.resolve()
    prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".bowtie2-", dir=prefix.parent) as work:
        work = Path(work)
        archive = args.archive
        if archive is None:
            archive = work / "release.zip"
            with urlopen(release_url(arch), timeout=90) as response, archive.open("xb") as dst:
                shutil.copyfileobj(response, dst)
        prepared = work / "prefix"
        extract_release(archive, prepared, arch)
        for tool in WRAPPERS:
            output = subprocess.check_output([prepared / "bin" / tool, "--version"], text=True)
            if output.splitlines()[0].split()[-1] != VERSION:
                raise ValueError(f"Unexpected version reported by {tool}")
        try:
            prepared.rename(prefix)
        except OSError as error:
            if error.errno not in (errno.EEXIST, errno.ENOTEMPTY) or not prefix.is_dir():
                raise
            for candidate in prepared.rglob("*"):
                if candidate.is_file():
                    existing = prefix / candidate.relative_to(prepared)
                    if (
                        existing.is_symlink()
                        or not existing.is_file()
                        or digest(existing) != digest(candidate)
                    ):
                        raise ValueError(f"Existing installation differs at {existing}") from error
                    if os.access(candidate, os.X_OK) and not os.access(existing, os.X_OK):
                        raise ValueError(
                            f"Existing command is not executable: {existing}"
                        ) from error


if __name__ == "__main__":
    main()
