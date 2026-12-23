#!/usr/bin/env python3
"""Preflight CPU feature, RUSTFLAGS portability, and Polars SIGILL guard for SGE/Linux compute nodes.

Run inside the actual SGE compute-node job (not only the login node) before executing WASP2 or
Polars-Parquet workloads on heterogeneous Intel/AMD clusters.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from typing import Any


def parse_linux_cpuinfo_flags(cpuinfo_text: str) -> set[str]:
    flags: set[str] = set()
    for line in cpuinfo_text.splitlines():
        if line.lower().startswith("flags"):
            parts = line.split(":", 1)
            if len(parts) == 2:
                flags.update(tok.strip().lower() for tok in parts[1].split() if tok.strip())
                break
    return flags


def inspect_cpu_and_rustflags(
    cpuinfo_path: Path = Path("/proc/cpuinfo"),
    rustflags_env: str | None = None,
) -> dict[str, Any]:
    if rustflags_env is None:
        rustflags_env = os.environ.get("RUSTFLAGS", "")
    system = platform.system()
    machine = platform.machine().lower()
    has_avx2: bool | None = None
    has_bmi2: bool | None = None
    has_fma: bool | None = None

    if system == "Linux" and machine in {"x86_64", "amd64"} and cpuinfo_path.is_file():
        flags = parse_linux_cpuinfo_flags(
            cpuinfo_path.read_text(encoding="utf-8", errors="replace")
        )
        has_avx2 = "avx2" in flags
        has_bmi2 = "bmi2" in flags
        has_fma = "fma" in flags

    forbidden_native = "target-cpu=native" in rustflags_env.replace(" ", "")
    requires_lts_polars = (has_avx2 is False) or (has_bmi2 is False)

    return {
        "system": system,
        "machine": machine,
        "hostname": platform.node(),
        "has_avx2": has_avx2,
        "has_bmi2": has_bmi2,
        "has_fma": has_fma,
        "requires_polars_lts_cpu": requires_lts_polars,
        "rustflags": rustflags_env,
        "forbidden_target_cpu_native_detected": forbidden_native,
    }


def probe_polars_in_subprocess(python_exe: str = sys.executable) -> dict[str, Any]:
    """Run a tiny Polars DataFrame operation in a subprocess so SIGILL cannot crash the parent."""
    code = (
        "import json, polars as pl; "
        "df = pl.DataFrame({'a': [1, 2, 3], 'b': [4, 5, 6]}); "
        "s = int(df.select((pl.col('a') + pl.col('b')).sum()).item()); "
        "print(json.dumps({'polars_version': pl.__version__, 'sum_check': s}))"
    )
    proc = subprocess.run([python_exe, "-B", "-c", code], capture_output=True, text=True)
    if proc.returncode != 0:
        return {
            "ok": False,
            "returncode": proc.returncode,
            "stderr": proc.stderr.strip(),
            "likely_sigill_non_avx2": proc.returncode in (-4, 132),
        }
    data = json.loads(proc.stdout.strip())
    return {"ok": data.get("sum_check") == 21, "returncode": 0, **data}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--forbid-target-cpu-native", action="store_true", default=True)
    ap.add_argument("--json-out", type=Path, default=None)
    args = ap.parse_args()

    info = inspect_cpu_and_rustflags()
    polars_probe = probe_polars_in_subprocess()
    report = {**info, "polars_probe": polars_probe}
    if args.json_out is not None:
        args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))

    if args.forbid_target_cpu_native and info["forbidden_target_cpu_native_detected"]:
        print(
            "ERROR: RUSTFLAGS contains target-cpu=native; portable cluster builds must omit it.",
            file=sys.stderr,
        )
        return 2
    if not polars_probe["ok"]:
        print(
            "ERROR: Polars runtime probe failed. On non-AVX2 CPUs replace AVX2 `polars` with "
            "`polars-lts-cpu` using:\n"
            '  pip install "wasp2[legacy-cpu]" && pip uninstall -y polars && '
            'pip install --force-reinstall --no-deps "polars-lts-cpu>=1.0.0,<2.0"',
            file=sys.stderr,
        )
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
