"""Verify the private HG00731 reconstruction before running regression tests."""

import argparse
import hashlib
from pathlib import Path

# Frozen inputs and baseline outputs. Never derive these from a candidate build.
SHA256 = {
    "chr21.bam": "8f2668e02e65d9344cfdebec3d7f660511a63cbd1f46246e7e2b4583895eda2d",
    "chr21.bam.bai": "cf08803efdb38ec812a9aa6c60886294a49b8be35f575a7e18fc8e9af5ed96db",
    "chr21.vcf.gz": "8e9eb2127fda396c03ff20c7c4338e1ca7d6902e55441515bda0e96cb02634ce",
    "chr21.vcf.gz.tbi": "23cbe3c4f6173517cc495921b531894a480141dcb527138b29d8243797cab5bf",
    "expected_analysis.tsv": "d94ef00fad5c606955f7f5908b82f6d909200b292adc48f926164d9ba4a1d873",
    "expected_counts.tsv": "3854cc5a2de926a488b602296baff6ea2f84665d88ad214bd6b3910561c80569",
    "expected_r1.fq.gz": "7fb8b7403d4561273fab02b282acb78c3fa11071e83a0b935408f2424eae83be",
    "expected_r2.fq.gz": "999fc564447b0ae1abb8e68f0c7ee2fea39b43ef4c41a13cfafbff4edac0ebf1",
}


def verify(directory: Path) -> list[str]:
    """Report every missing, unreadable or changed file in one pass."""
    errors = []
    for name, expected in SHA256.items():
        path = directory / name
        if not path.is_file():
            errors.append(f"{name}: missing or not a regular file")
            continue

        digest = hashlib.sha256()
        try:
            with path.open("rb") as stream:
                for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                    digest.update(chunk)
        except OSError as exc:
            errors.append(f"{name}: {exc}")
            continue
        if digest.hexdigest() != expected:
            errors.append(f"{name}: SHA-256 mismatch")
    return errors


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Extracted private fixture directory")
    args = parser.parse_args()
    errors = verify(args.directory)
    if errors:
        parser.exit(1, "\n".join(errors) + "\n")
    print(f"Verified {len(SHA256)} HG00731 fixture files")


if __name__ == "__main__":
    main()
