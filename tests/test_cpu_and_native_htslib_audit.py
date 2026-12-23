"""Tests for SGE non-AVX2 CPU/Polars preflight (Commit E2) and independent native HTSlib audit (Commit E3)."""

from __future__ import annotations

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load_script(rel_path: str):
    path = ROOT / rel_path
    spec = importlib.util.spec_from_file_location(path.stem, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_cpu_preflight_detects_non_avx2_and_target_cpu_native() -> None:
    mod = _load_script("scripts/check_cpu_and_polars_compat.py")
    ivy_bridge_cpuinfo = "processor\t: 0\nflags\t\t: fpu vme sse sse2 ssse3 sse4_1 sse4_2 avx\n"
    flags = mod.parse_linux_cpuinfo_flags(ivy_bridge_cpuinfo)
    assert "avx" in flags and "avx2" not in flags

    info_bad = mod.inspect_cpu_and_rustflags(rustflags_env="-C target-cpu=native -O")
    assert info_bad["forbidden_target_cpu_native_detected"] is True

    info_ok = mod.inspect_cpu_and_rustflags(rustflags_env="-C opt-level=3")
    assert info_ok["forbidden_target_cpu_native_detected"] is False

    probe = mod.probe_polars_in_subprocess()
    assert probe["ok"] is True and probe["sum_check"] == 21


def test_independent_native_htslib_audit_rules_and_runtime_collection() -> None:
    mod = _load_script("scripts/audit_linked_native_htslib.py")
    assert mod.is_supported_htslib_version("1.19.1") is False
    assert mod.is_supported_htslib_version("1.24") is False
    assert mod.is_supported_htslib_version("1.23.3") is True
    assert mod.is_supported_htslib_version("1.24.1") is True
    assert mod.is_supported_htslib_version("1.25") is True
    assert mod.is_supported_samtools_version("1.24") is False
    assert mod.is_supported_samtools_version("1.24.1") is True

    inv = mod.collect_linked_native_inventory()
    origins = {(c["origin"], c["library"]) for c in inv["components"]}
    assert ("wasp2_rust", "htslib") in origins
    assert ("pysam", "htslib") in origins
    assert ("pysam", "samtools") in origins
    assert ("cyvcf2", "htslib") in origins
