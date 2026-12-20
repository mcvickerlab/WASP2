#!/usr/bin/env python3
"""Automated scientific acceptance gate and deterministic micro-benchmark reporter.

Runs the WASP2 scientific acceptance gate (unless ``--skip-gate`` is supplied) and a
suite of deterministic micro-benchmarks, evaluates measured timings and memory usage
against ``tests/data/perf_baseline_contract.json``, and emits machine-readable JSON
and GitHub Step Summary Markdown reports.
"""

from __future__ import annotations

import argparse
import datetime as dt
import importlib.metadata
import importlib.util
import json
import math
import platform
import re
import statistics
import subprocess
import sys
import tempfile
import time
import tracemalloc
from collections.abc import Callable
from pathlib import Path
from typing import Any

import numpy as np

REPORT_SCHEMA_VERSION = "1.0"
REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONTRACT_PATH = REPO_ROOT / "tests" / "data" / "perf_baseline_contract.json"

_PYTEST_COUNT_PATTERNS = {
    "passed": re.compile(r"(\d+)\s+passed\b"),
    "failed": re.compile(r"(\d+)\s+failed\b"),
    "skipped": re.compile(r"(\d+)\s+skipped\b"),
    "errors": re.compile(r"(\d+)\s+errors?\b"),
}


def _load_src_module(module_name: str, rel_path: str) -> Any:
    """Load a pure-Python module directly from ``src/`` without shadowing ``wasp2_rust``."""
    module_path = REPO_ROOT / rel_path
    if not module_path.is_file():
        raise ImportError(f"Cannot locate {module_name} at {module_path}")
    spec = importlib.util.spec_from_file_location(module_name, module_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Failed to construct import spec for {module_name} at {module_path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[module_name] = module
    spec.loader.exec_module(module)
    return module


def _resolve_wasp2_symbols() -> tuple[Any, Callable[..., Any], type[Any]]:
    """Import ``wasp2_rust``, ``_indexed_window_expand_and_slice``, and ``AltProjectionIndex``."""
    # Always import the compiled native extension first so site-packages takes precedence.
    import wasp2_rust

    try:
        from wasp2.alt_projection import AltProjectionIndex
    except ImportError:
        alt_mod = _load_src_module("wasp2.alt_projection", "src/wasp2/alt_projection.py")
        AltProjectionIndex = alt_mod.AltProjectionIndex

    try:
        from wasp2.combinatorics_indels import _indexed_window_expand_and_slice
    except ImportError:
        comb_mod = _load_src_module(
            "wasp2.combinatorics_indels", "src/wasp2/combinatorics_indels.py"
        )
        _indexed_window_expand_and_slice = comb_mod._indexed_window_expand_and_slice

    return wasp2_rust, _indexed_window_expand_and_slice, AltProjectionIndex


def _detect_git_sha() -> str:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            cwd=REPO_ROOT,
            stderr=subprocess.DEVNULL,
            text=True,
            timeout=5,
        )
        sha = out.strip()
        return sha if sha else "unknown"
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def _detect_wasp2_version() -> str:
    try:
        return importlib.metadata.version("wasp2")
    except importlib.metadata.PackageNotFoundError:
        try:
            import wasp2

            return str(getattr(wasp2, "__version__", "unknown"))
        except ImportError:
            return "unknown"


def _detect_research_linear_enabled(wasp2_rust_mod: Any) -> bool:
    probe = getattr(wasp2_rust_mod, "research_linear_enabled", None)
    if callable(probe):
        return bool(probe())
    return bool(getattr(wasp2_rust_mod, "RESEARCH_LINEAR", False))


def _parse_pytest_summary(output: str) -> dict[str, int | None]:
    counts: dict[str, int | None] = {
        "passed": None,
        "failed": None,
        "skipped": None,
        "errors": None,
    }
    for line in reversed(output.splitlines()):
        stripped = line.strip()
        if not stripped:
            continue
        matched_any = False
        parsed: dict[str, int] = {}
        for key, pattern in _PYTEST_COUNT_PATTERNS.items():
            m = pattern.search(stripped)
            if m:
                parsed[key] = int(m.group(1))
                matched_any = True
        if matched_any:
            counts["passed"] = parsed.get("passed", 0)
            counts["failed"] = parsed.get("failed", 0)
            counts["skipped"] = parsed.get("skipped", 0)
            counts["errors"] = parsed.get("errors", 0)
            break
    return counts


def run_scientific_gate(gate_contract: dict[str, Any]) -> dict[str, Any]:
    """Execute ``python -m tests.scientific_gate`` and validate against contract expectations."""
    module_name = str(gate_contract.get("module", "tests.scientific_gate"))
    min_passed = int(gate_contract.get("min_passed", 1))
    max_failed = int(gate_contract.get("max_failed", 0))
    max_skipped = int(gate_contract.get("max_skipped", 0))

    start = time.perf_counter()
    proc = subprocess.run(
        [sys.executable, "-m", module_name],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    duration_s = round(time.perf_counter() - start, 4)

    combined = "\n".join(part for part in (proc.stdout, proc.stderr) if part)
    counts = _parse_pytest_summary(combined)

    reasons: list[str] = []
    if proc.returncode != 0:
        reasons.append(f"scientific gate exited with status {proc.returncode}")
    passed = counts["passed"]
    failed = counts["failed"]
    skipped = counts["skipped"]
    errors = counts["errors"]
    if passed is None:
        reasons.append("unable to parse pytest summary counts from scientific gate output")
    else:
        if passed < min_passed:
            reasons.append(f"passed tests ({passed}) below min_passed ({min_passed})")
        if (failed or 0) > max_failed:
            reasons.append(f"failed tests ({failed}) exceeded max_failed ({max_failed})")
        if (errors or 0) > 0:
            reasons.append(f"error tests ({errors}) must be 0")
        if (skipped or 0) > max_skipped:
            reasons.append(f"skipped tests ({skipped}) exceeded max_skipped ({max_skipped})")

    status = "pass" if not reasons else "fail"
    return {
        "skipped": False,
        "module": module_name,
        "status": status,
        "passed": passed,
        "failed": failed,
        "skipped_tests": skipped,
        "errors": errors,
        "exit_code": proc.returncode,
        "duration_s": duration_s,
        "contract": {
            "min_passed": min_passed,
            "max_failed": max_failed,
            "max_skipped": max_skipped,
        },
        "reasons": reasons,
    }


def _build_sweep_line_fixture() -> tuple[list[dict[str, Any]], list[tuple[int, int]], int, int]:
    """Build deterministic 20,000-site / 400-span synthetic windowing inputs."""
    n_sites = 20_000
    n_spans = 400
    stride = 2_000
    contig_len = 50_000_000
    eff_flank_bp = 600

    clean_sites: list[dict[str, Any]] = []
    for idx in range(n_sites):
        pos0 = 10_000 + idx * stride
        mod = idx % 10
        if mod == 0:
            # 12 bp deletion exercising variable-length boundary straddling
            ref = "ACGTACGTACGT"
            alt = "A"
        elif mod == 5:
            # 6 bp insertion
            ref = "G"
            alt = "GTTACGT"
        else:
            ref = "A"
            alt = "G"
        clean_sites.append(
            {
                "chrom": "chr1",
                "pos0": pos0,
                "pos1": pos0 + 1,
                "alleles": [ref, alt],
                "is_focal_indel": (mod == 0),
                "ps_opt": 1,
            }
        )

    span_step = n_sites // n_spans
    merged_spans: list[tuple[int, int]] = []
    for s_idx in range(n_spans):
        anchor_site = clean_sites[s_idx * span_step + 5]
        sp_lo = max(0, int(anchor_site["pos0"]) - 450)
        sp_hi = min(contig_len, int(anchor_site["pos0"]) + 450)
        merged_spans.append((sp_lo, sp_hi))

    return clean_sites, merged_spans, contig_len, eff_flank_bp


def _write_synthetic_counts_tsv(path: Path, n_regions: int = 500) -> tuple[int, int, int]:
    """Write a deterministic synthetic count table with varied depths and balanced sentinels."""
    rng = np.random.default_rng(20261219)
    lines = ["chrom\tpos\tref\talt\tGT\tregion\tref_count\talt_count\tother_count\n"]
    pos = 1_000
    min_raw_depth: int | None = None
    max_raw_depth: int | None = None
    for r_idx in range(n_regions):
        region = f"reg_{r_idx:04d}"
        # Keep first 10 regions strictly 50:50 balanced at varied depths for exact null checks.
        if r_idx < 10:
            half = 25 + 10 * r_idx
            total = 2 * half
            min_raw_depth = total if min_raw_depth is None else min(min_raw_depth, total)
            max_raw_depth = total if max_raw_depth is None else max(max_raw_depth, total)
            lines.append(f"chr1\t{pos}\tA\tG\t0|1\t{region}\t{half}\t{half}\t0\n")
            pos += 500
            continue

        # Multi-SNP regions with diverse depths (20..220) to condition linear dispersion fits.
        n_snps = 2
        depth_tier = 20 + int((r_idx % 20) * 10)
        prob = 0.50 if (r_idx % 5 != 0) else (0.72 if (r_idx % 10 == 0) else 0.28)
        for _ in range(n_snps):
            total = int(depth_tier + rng.integers(0, 15))
            ref_c = int(rng.binomial(total, prob))
            alt_c = total - ref_c
            min_raw_depth = total if min_raw_depth is None else min(min_raw_depth, total)
            max_raw_depth = total if max_raw_depth is None else max(max_raw_depth, total)
            lines.append(f"chr1\t{pos}\tA\tG\t0|1\t{region}\t{ref_c}\t{alt_c}\t0\n")
            pos += 250
    path.write_text("".join(lines), encoding="utf-8")
    assert min_raw_depth is not None and max_raw_depth is not None
    return n_regions, min_raw_depth, max_raw_depth


def _write_synthetic_alt_fixture(
    path: Path, n_valid: int = 500, n_ambiguous: int = 50
) -> tuple[dict[str, int], list[tuple[str, int, int, str]]]:
    """Write a deterministic GRCh38-style .alt SAM file and 2,000 query intervals."""
    contig_lengths: dict[str, int] = {
        "chr1": 248_956_422,
        "chr6": 170_805_979,
        "chr19": 58_617_616,
    }
    primary_chroms = ("chr1", "chr6", "chr19")
    sam_lines = [
        "@HD\tVN:1.6\tSO:unsorted\n",
        "@SQ\tSN:chr1\tLN:248956422\n",
        "@SQ\tSN:chr6\tLN:170805979\n",
        "@SQ\tSN:chr19\tLN:58617616\n",
    ]
    valid_names: list[str] = []
    for idx in range(n_valid):
        prim = primary_chroms[idx % len(primary_chroms)]
        alt_name = f"{prim}_SYNTH{idx:04d}_alt"
        # Multi-block CIGAR: 100S 4000M 10I 3000M 5D 2890M => total query length 10,000 bp
        contig_lengths[alt_name] = 10_000
        flag = 0 if (idx % 2 == 0) else 16
        pos1 = 100_000 + idx * 25_000
        cigar = "100S4000M10I3000M5D2890M"
        sam_lines.append(f"{alt_name}\t{flag}\t{prim}\t{pos1}\t60\t{cigar}\t*\t0\t0\t*\t*\n")
        valid_names.append(alt_name)

    ambiguous_names: list[str] = []
    for idx in range(n_ambiguous):
        prim = primary_chroms[idx % len(primary_chroms)]
        alt_name = f"{prim}_AMBIG{idx:04d}_alt"
        contig_lengths[alt_name] = 5_000
        pos1 = 500_000 + idx * 10_000
        sam_lines.append(f"{alt_name}\t0\t{prim}\t{pos1}\t60\t5000M\t*\t0\t0\t*\t*\n")
        sam_lines.append(f"{alt_name}\t0\t{prim}\t{pos1 + 5000}\t60\t5000M\t*\t0\t0\t*\t*\n")
        ambiguous_names.append(alt_name)

    path.write_text("".join(sam_lines), encoding="utf-8")

    queries: list[tuple[str, int, int, str]] = []
    for q_idx in range(2_000):
        bucket = q_idx % 10
        if bucket < 7:
            # Valid ungapped query inside the 4000M block (works for forward & reverse orientations)
            alt_name = valid_names[q_idx % n_valid]
            if (q_idx % n_valid) % 2 == 0:
                queries.append((alt_name, 500, 900, "projected"))
            else:
                # Reverse strand maps [start0, end0) -> [10000-end0, 10000-start0) into [100, 4100)
                queries.append((alt_name, 7_000, 7_400, "projected"))
        elif bucket == 7:
            # Crosses the 10I insertion gap at oriented q_pos=[4100, 4110)
            alt_idx = q_idx % n_valid
            alt_name = valid_names[alt_idx]
            if alt_idx % 2 == 0:
                queries.append((alt_name, 4_050, 4_200, "gapped_or_unprojected"))
            else:
                queries.append((alt_name, 5_800, 5_950, "gapped_or_unprojected"))
        elif bucket == 8:
            alt_name = ambiguous_names[q_idx % n_ambiguous]
            queries.append((alt_name, 200, 600, "ambiguous_or_multihit_alt"))
        else:
            queries.append(("chr1", 100_000, 100_400, "non_alt_contig"))

    return contig_lengths, queries


def _measure_benchmark(
    fn: Callable[[], None],
    *,
    warmup_iterations: int,
    iterations: int,
) -> tuple[float, float, float, float]:
    """Run timed iterations without tracemalloc overhead, then measure peak tracemalloc MiB."""
    for _ in range(max(0, warmup_iterations)):
        fn()

    samples_ms: list[float] = []
    for _ in range(max(1, iterations)):
        t0 = time.perf_counter()
        fn()
        samples_ms.append((time.perf_counter() - t0) * 1000.0)

    tracemalloc.start()
    try:
        tracemalloc.reset_peak()
        fn()
        _, peak_bytes = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    median_ms = round(float(statistics.median(samples_ms)), 4)
    min_ms = round(float(min(samples_ms)), 4)
    max_ms = round(float(max(samples_ms)), 4)
    peak_mib = round(peak_bytes / (1024.0 * 1024.0), 4)
    return median_ms, min_ms, max_ms, peak_mib


def _evaluate_benchmark_result(
    name: str,
    spec: dict[str, Any],
    *,
    median_ms: float,
    min_ms: float,
    max_ms: float,
    peak_mib: float,
) -> dict[str, Any]:
    max_median_ms = float(spec["max_median_ms"])
    ceiling_mib = float(spec["max_peak_tracemalloc_mib"])
    baseline_raw = spec.get("baseline_median_ms")
    factor_raw = spec.get("max_regression_factor")

    baseline_median_ms = float(baseline_raw) if baseline_raw is not None else None
    max_regression_factor = float(factor_raw) if factor_raw is not None else None

    ceiling_ms = max_median_ms
    if (
        baseline_median_ms is not None
        and max_regression_factor is not None
        and baseline_median_ms > 0.0
        and max_regression_factor > 0.0
    ):
        ceiling_ms = min(max_median_ms, baseline_median_ms * max_regression_factor)

    regression_ratio = (
        round(median_ms / baseline_median_ms, 4)
        if baseline_median_ms is not None and baseline_median_ms > 0.0
        else None
    )

    failures: list[str] = []
    if median_ms > ceiling_ms:
        failures.append(f"median_ms ({median_ms:.4f}) exceeded ceiling_ms ({ceiling_ms:.4f})")
    if peak_mib > ceiling_mib:
        failures.append(
            f"peak_tracemalloc_mib ({peak_mib:.4f}) exceeded ceiling_mib ({ceiling_mib:.4f})"
        )

    return {
        "name": name,
        "description": str(spec.get("description", "")),
        "iterations": int(spec.get("iterations", 5)),
        "median_ms": median_ms,
        "min_ms": min_ms,
        "max_ms": max_ms,
        "peak_tracemalloc_mib": peak_mib,
        "baseline_median_ms": baseline_median_ms,
        "max_regression_factor": max_regression_factor,
        "regression_ratio": regression_ratio,
        "ceiling_ms": round(ceiling_ms, 6),
        "ceiling_mib": round(ceiling_mib, 4),
        "status": "pass" if not failures else "fail",
        "failures": failures,
    }


def run_microbenchmarks(
    benchmarks_contract: dict[str, dict[str, Any]],
    *,
    wasp2_rust_mod: Any,
    sweep_fn: Callable[..., Any],
    alt_index_cls: type[Any],
    research_linear_enabled: bool,
) -> dict[str, dict[str, Any]]:
    """Run all deterministic micro-benchmarks declared in the performance contract."""
    clean_sites, merged_spans, contig_len, eff_flank_bp = _build_sweep_line_fixture()

    with tempfile.TemporaryDirectory(prefix="wasp2_ci_d_") as tmp_dir:
        tmp_root = Path(tmp_dir)
        counts_tsv = tmp_root / "synthetic_counts.tsv"
        n_regions, min_raw_depth, max_raw_depth = _write_synthetic_counts_tsv(
            counts_tsv, n_regions=500
        )

        alt_sam = tmp_root / "synthetic_grch38.fa.alt"
        contig_lengths, alt_queries = _write_synthetic_alt_fixture(
            alt_sam, n_valid=500, n_ambiguous=50
        )

        def bench_vcf_sweep_line_windowing() -> None:
            windows = sweep_fn(clean_sites, merged_spans, contig_len, eff_flank_bp)
            if len(windows) != len(merged_spans):
                raise AssertionError(
                    f"Expected {len(merged_spans)} windows, observed {len(windows)}"
                )
            total_sliced = sum(len(in_win) for _, _, in_win in windows)
            if total_sliced <= 0:
                raise AssertionError("Expected non-empty sliced windows")

        def bench_single_dispersion_centered() -> None:
            out = wasp2_rust_mod.analyze_imbalance_run(
                str(counts_tsv),
                min_count=10,
                pseudocount=1,
                method="single",
                phased=False,
                region_col="region",
                numeric_policy="centered",
            )
            if out["numeric_policy"] != "centered":
                raise AssertionError(
                    f"Expected centered numeric_policy, got {out['numeric_policy']!r}"
                )
            results = out["results"]
            if len(results) != n_regions:
                raise AssertionError(f"Expected {n_regions} regions, got {len(results)}")
            balanced_pvals = [
                row["pval"] for row in results if row["region"] in ("reg_0000", "reg_0001")
            ]
            if any(abs(p - 1.0) > 1e-12 for p in balanced_pvals):
                raise AssertionError(f"Balanced centered p-values drifted: {balanced_pvals}")

        def bench_linear_dispersion_bounded() -> None:
            out = wasp2_rust_mod.analyze_imbalance_run(
                str(counts_tsv),
                min_count=10,
                pseudocount=1,
                method="linear",
                phased=False,
                region_col="region",
            )
            results = out["results"]
            if len(results) != n_regions:
                raise AssertionError(f"Expected {n_regions} regions, got {len(results)}")
            d1 = out.get("linear_d1")
            d2 = out.get("linear_d2")
            center = out.get("linear_depth_center")
            scale = out.get("linear_depth_scale")
            if not (
                isinstance(d1, (int, float))
                and math.isfinite(d1)
                and isinstance(d2, (int, float))
                and math.isfinite(d2)
                and isinstance(center, (int, float))
                and math.isfinite(center)
                and isinstance(scale, (int, float))
                and math.isfinite(scale)
                and scale > 0.0
            ):
                raise AssertionError(f"Non-finite linear dispersion parameters: {out}")
            if not (
                math.isclose(center, -2.0, abs_tol=1e-12)
                and math.isclose(scale, 1.0, abs_tol=1e-12)
            ):
                raise AssertionError(
                    f"Expected raw-depth linear standardization (-2.0, 1.0) for pseudocount=1, "
                    f"got ({center}, {scale})"
                )
            for depth in (min_raw_depth, max_raw_depth):
                logit = d1 + d2 * (depth - center) / scale
                if not math.isfinite(logit) or abs(logit) > 10.0 + 1e-9:
                    raise AssertionError(
                        f"Linear dispersion endpoint logit out of [-10, 10] bound at depth={depth}: "
                        f"{logit} (research_linear_enabled={research_linear_enabled})"
                    )

        def bench_alt_projection_lookup() -> None:
            index = alt_index_cls.from_alt_file(alt_sam, contig_lengths)
            if index.file_corrupt:
                raise AssertionError("Synthetic .alt file unexpectedly flagged corrupt")
            if index.valid_alt_contig_count != 500 or index.ambiguous_alt_contig_count != 50:
                raise AssertionError(
                    f"Unexpected ALT index counts: valid={index.valid_alt_contig_count}, "
                    f"ambiguous={index.ambiguous_alt_contig_count}"
                )
            projected_hits = 0
            for chrom, lo0, hi0, expected_reason in alt_queries:
                proj, reason = index.project(chrom, lo0, hi0)
                if reason != expected_reason:
                    raise AssertionError(
                        f"Projection mismatch for {chrom}:{lo0}-{hi0}: "
                        f"got {reason!r}, expected {expected_reason!r}"
                    )
                if proj is not None:
                    projected_hits += 1
            if projected_hits != 1_400:
                raise AssertionError(f"Expected 1400 projected hits, got {projected_hits}")

        runners: dict[str, Callable[[], None]] = {
            "vcf_sweep_line_windowing": bench_vcf_sweep_line_windowing,
            "single_dispersion_centered": bench_single_dispersion_centered,
            "linear_dispersion_bounded": bench_linear_dispersion_bounded,
            "alt_projection_lookup": bench_alt_projection_lookup,
        }

        unknown = [name for name in benchmarks_contract if name not in runners]
        if unknown:
            raise ValueError(f"Unknown benchmark(s) in contract: {', '.join(sorted(unknown))}")

        results: dict[str, dict[str, Any]] = {}
        for name, spec in benchmarks_contract.items():
            median_ms, min_ms, max_ms, peak_mib = _measure_benchmark(
                runners[name],
                warmup_iterations=int(spec.get("warmup_iterations", 1)),
                iterations=int(spec.get("iterations", 5)),
            )
            results[name] = _evaluate_benchmark_result(
                name,
                spec,
                median_ms=median_ms,
                min_ms=min_ms,
                max_ms=max_ms,
                peak_mib=peak_mib,
            )
        return results


def render_markdown_summary(report: dict[str, Any]) -> str:
    """Render a GitHub Step Summary / release-readiness Markdown report."""
    status_icon = {
        "pass": "✅ PASS",
        "fail": "❌ FAIL",
        "skipped": "⏭️ SKIPPED",
    }
    overall_badge = status_icon.get(report["overall_status"], report["overall_status"].upper())
    gate = report["gate"]
    gate_badge = status_icon.get(gate["status"], gate["status"].upper())

    lines = [
        "# WASP2 Scientific Acceptance & Performance Report",
        "",
        f"**Overall Status:** {overall_badge}",
        "",
        "## Reproducibility Metadata",
        "",
        "| Field | Value |",
        "| --- | --- |",
        f"| Schema Version | `{report['schema_version']}` |",
        f"| Timestamp (UTC) | `{report['timestamp_utc']}` |",
        f"| Git SHA | `{report['git_sha']}` |",
        f"| WASP2 Version | `{report['wasp2_version']}` |",
        f"| Python Version | `{report['python_version']}` |",
        f"| Platform | `{report['platform']}` |",
        f"| Bounded Linear (`research-linear`) | `{report['research_linear_enabled']}` |",
        "",
        "## Scientific Acceptance Gate",
        "",
        "| Status | Exit Code | Passed | Failed | Skipped | Duration (s) |",
        "| --- | --- | --- | --- | --- | --- |",
        (
            f"| {gate_badge} | `{gate['exit_code']}` | `{gate['passed']}` | "
            f"`{gate['failed']}` | `{gate['skipped_tests']}` | `{gate['duration_s']:.4f}` |"
        ),
    ]
    if gate.get("reasons"):
        lines.append("")
        lines.append("**Gate Failure Details:**")
        for reason in gate["reasons"]:
            lines.append(f"- {reason}")

    lines.extend(
        [
            "",
            "## Micro-Benchmark Performance",
            "",
            "| Benchmark | Median (ms) | Min (ms) | Ceiling (ms) | Peak Memory (MiB) | Ceiling (MiB) | Status |",
            "| --- | ---: | ---: | ---: | ---: | ---: | --- |",
        ]
    )
    for name, bench in report["benchmarks"].items():
        badge = status_icon.get(bench["status"], bench["status"].upper())
        lines.append(
            f"| `{name}` | {bench['median_ms']:.4f} | {bench['min_ms']:.4f} | "
            f"{bench['ceiling_ms']:.4f} | {bench['peak_tracemalloc_mib']:.4f} | "
            f"{bench['ceiling_mib']:.4f} | {badge} |"
        )

    regressions = report.get("regressions") or []
    if regressions:
        lines.extend(["", "## Regressions Detected", ""])
        for item in regressions:
            if item == "scientific_gate":
                detail = "; ".join(gate.get("reasons") or ["scientific gate failed"])
                lines.append(f"- ❌ `scientific_gate`: {detail}")
            else:
                bench = report["benchmarks"].get(item, {})
                detail = "; ".join(bench.get("failures") or ["contract ceiling exceeded"])
                lines.append(f"- ❌ `{item}`: {detail}")

    lines.append("")
    return "\n".join(lines)


def generate_report(
    contract_path: Path = DEFAULT_CONTRACT_PATH,
    *,
    skip_gate: bool = False,
) -> dict[str, Any]:
    """Load contract, execute gate and micro-benchmarks, and return structured report dict."""
    resolved_contract = Path(contract_path).resolve()
    contract = json.loads(resolved_contract.read_text(encoding="utf-8"))

    wasp2_rust_mod, sweep_fn, alt_index_cls = _resolve_wasp2_symbols()
    research_linear_enabled = _detect_research_linear_enabled(wasp2_rust_mod)

    if skip_gate:
        gate_report: dict[str, Any] = {
            "skipped": True,
            "module": str(
                contract.get("scientific_gate", {}).get("module", "tests.scientific_gate")
            ),
            "status": "skipped",
            "passed": None,
            "failed": None,
            "skipped_tests": None,
            "errors": None,
            "exit_code": None,
            "duration_s": 0.0,
            "contract": contract.get("scientific_gate", {}),
            "reasons": [],
        }
    else:
        gate_report = run_scientific_gate(contract.get("scientific_gate", {}))

    benchmarks_report = run_microbenchmarks(
        contract["benchmarks"],
        wasp2_rust_mod=wasp2_rust_mod,
        sweep_fn=sweep_fn,
        alt_index_cls=alt_index_cls,
        research_linear_enabled=research_linear_enabled,
    )

    regressions: list[str] = []
    if gate_report["status"] == "fail":
        regressions.append("scientific_gate")
    for name, bench in benchmarks_report.items():
        if bench["status"] == "fail":
            regressions.append(name)

    overall_status = "fail" if regressions else "pass"
    return {
        "schema_version": REPORT_SCHEMA_VERSION,
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat(),
        "git_sha": _detect_git_sha(),
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "wasp2_version": _detect_wasp2_version(),
        "research_linear_enabled": research_linear_enabled,
        "contract_schema_version": str(contract.get("schema_version", "unknown")),
        "gate": gate_report,
        "benchmarks": benchmarks_report,
        "overall_status": overall_status,
        "regressions": regressions,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--contract",
        type=Path,
        default=DEFAULT_CONTRACT_PATH,
        help="Path to performance baseline contract JSON.",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Write machine-readable JSON acceptance and performance report to this path.",
    )
    parser.add_argument(
        "--markdown-out",
        type=Path,
        default=None,
        help="Write Markdown summary report to this path.",
    )
    parser.add_argument(
        "--skip-gate",
        action="store_true",
        help="Skip running python -m tests.scientific_gate (micro-benchmarks only).",
    )
    parser.add_argument(
        "--fail-on-regression",
        action="store_true",
        help="Exit with status 1 if the scientific gate fails or any benchmark exceeds its ceiling.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    report = generate_report(args.contract, skip_gate=args.skip_gate)
    markdown = render_markdown_summary(report)

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    if args.markdown_out is not None:
        args.markdown_out.parent.mkdir(parents=True, exist_ok=True)
        args.markdown_out.write_text(markdown, encoding="utf-8")

    if args.json_out is None and args.markdown_out is None:
        print(markdown)

    if args.fail_on_regression and report["overall_status"] != "pass":
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
