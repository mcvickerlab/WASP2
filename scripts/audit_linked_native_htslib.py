#!/usr/bin/env python3
"""Independently audit actual linked native HTSlib/Samtools versions in Rust, pysam, and cyvcf2.

Never assumes that updating standalone system HTSlib updates embedded copies inside
`wasp2_rust`, `pysam.libchtslib`, or `cyvcf2.cyvcf2`. Queries `hts_version()` directly from
each loaded binary and evaluates each component against `scripts/native_sbom.py`'s baseline.
"""

from __future__ import annotations

import argparse
import ctypes
import importlib
import importlib.util
import json
import re
import sys
from pathlib import Path
from typing import Any


def _cdll_hts_version(shared_lib_path: str) -> str:
    lib = ctypes.CDLL(shared_lib_path)
    fn = lib.hts_version
    fn.argtypes = []
    fn.restype = ctypes.c_char_p
    raw = fn()
    if not raw:
        raise RuntimeError(f"hts_version() returned NULL for {shared_lib_path}")
    return raw.decode("utf-8")


def is_supported_htslib_version(version: str) -> bool:
    """Matches scripts/native_sbom.py security baseline (1.21.3+, 1.22.4+, 1.23.3+, 1.24.1+, 1.25+)."""
    m = re.fullmatch(r"(\d+)\.(\d+)(?:\.(\d+))?(?:-\d+-g[0-9a-fA-F]+)?", version)
    if m is None:
        return False
    major, minor, patch = (int(v or 0) for v in m.groups())
    if major != 1:
        return False
    min_patch = {21: 3, 22: 4, 23: 3, 24: 1}.get(minor)
    return minor >= 25 or (min_patch is not None and patch >= min_patch)


def is_supported_samtools_version(version: str) -> bool:
    """Matches scripts/native_sbom.py security baseline (1.24.1+ or 1.25+)."""
    m = re.fullmatch(r"(\d+)\.(\d+)(?:\.(\d+))?(?:-\d+-g[0-9a-fA-F]+)?", version)
    if m is None:
        return False
    major, minor, patch = (int(v or 0) for v in m.groups())
    return major == 1 and (minor >= 25 or (minor == 24 and patch >= 1))


def collect_linked_native_inventory() -> dict[str, Any]:
    rust = importlib.import_module("wasp2_rust")
    pysam = importlib.import_module("pysam")
    pysam_lib = importlib.import_module("pysam.libchtslib")
    pysam_ver = importlib.import_module("pysam.version")

    rust_hts = getattr(rust, "__htslib_version__", None)
    pysam_hts = _cdll_hts_version(pysam_lib.__file__)
    pysam_samtools = getattr(pysam_ver, "__samtools_version__", None)
    pysam_bcftools = getattr(pysam_ver, "__bcftools_version__", None)

    components: list[dict[str, Any]] = [
        {
            "origin": "wasp2_rust",
            "binary": getattr(rust, "__file__", None),
            "library": "htslib",
            "version": rust_hts,
            "evidence": "wasp2_rust.__htslib_version__ (hts_version())",
            "meets_security_baseline": bool(rust_hts and is_supported_htslib_version(rust_hts)),
        },
        {
            "origin": "pysam",
            "binary": pysam_lib.__file__,
            "package_version": pysam.__version__,
            "library": "htslib",
            "version": pysam_hts,
            "evidence": "ctypes.CDLL(pysam.libchtslib.__file__).hts_version()",
            "meets_security_baseline": is_supported_htslib_version(pysam_hts),
        },
        {
            "origin": "pysam",
            "binary": pysam_lib.__file__,
            "package_version": pysam.__version__,
            "library": "samtools",
            "version": pysam_samtools,
            "evidence": "pysam.version.__samtools_version__",
            "meets_security_baseline": bool(
                pysam_samtools and is_supported_samtools_version(pysam_samtools)
            ),
        },
        {
            "origin": "pysam",
            "binary": pysam_lib.__file__,
            "package_version": pysam.__version__,
            "library": "bcftools",
            "version": pysam_bcftools,
            "evidence": "pysam.version.__bcftools_version__",
            "meets_security_baseline": True,
        },
    ]

    if importlib.util.find_spec("cyvcf2") is not None:
        cy = importlib.import_module("cyvcf2")
        cy_ext = importlib.import_module("cyvcf2.cyvcf2")
        cy_hts = _cdll_hts_version(cy_ext.__file__)
        components.append(
            {
                "origin": "cyvcf2",
                "binary": cy_ext.__file__,
                "package_version": getattr(cy, "__version__", None),
                "library": "htslib",
                "version": cy_hts,
                "evidence": "ctypes.CDLL(cyvcf2.cyvcf2.__file__).hts_version()",
                "meets_security_baseline": is_supported_htslib_version(cy_hts),
            }
        )
    else:
        components.append(
            {
                "origin": "cyvcf2",
                "binary": None,
                "package_version": None,
                "library": "htslib",
                "version": None,
                "evidence": "optional dependency not installed",
                "meets_security_baseline": True,
            }
        )

    all_pass = all(c["meets_security_baseline"] for c in components)
    return {
        "python": sys.version.split()[0],
        "all_embedded_libraries_meet_security_baseline": all_pass,
        "components": components,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--require-baseline", action="store_true")
    ap.add_argument("--json-out", type=Path, default=None)
    args = ap.parse_args()

    inv = collect_linked_native_inventory()
    if args.json_out is not None:
        args.json_out.write_text(json.dumps(inv, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(inv, indent=2))
    if args.require_baseline and not inv["all_embedded_libraries_meet_security_baseline"]:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
