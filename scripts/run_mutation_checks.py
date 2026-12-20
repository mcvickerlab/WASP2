#!/usr/bin/env python3
"""Targeted, isolated mutation testing runner for WASP2 scientific guard predicates.

Applies deterministic, AST-validated source mutations inside a temporary copy of
the pure-Python ``src/`` tree (never modifying the repository working tree) and
executes targeted pytest checks to verify each mutant is killed.
"""

from __future__ import annotations

import argparse
import ast
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
PURE_PYTHON_PACKAGES = ("analysis", "counting", "mapping", "wasp2")
RUST_MUTANT_FILES = ("src/analysis.rs", "src/competitor_filter.rs")


@dataclass(frozen=True)
class MutantSpec:
    """Definition of one surgical, deterministic scientific guard mutation."""

    mutant_id: str
    rel_path: str
    description: str
    original: str
    mutated: str
    tests: tuple[str, ...]


MUTANT_SPECS: tuple[MutantSpec, ...] = (
    MutantSpec(
        mutant_id="alt_projection_flank_guard",
        rel_path="src/wasp2/alt_projection.py",
        description="Weaken +/-25 bp ALT projection flank guard from OR to AND",
        original=(
            "        if (\n"
            "            proj.primary_start0 > focal_pos0 - flank_bp\n"
            "            or proj.primary_end0 < focal_pos0 + len(focal_ref_u) + flank_bp\n"
            "        ):"
        ),
        mutated=(
            "        if (\n"
            "            proj.primary_start0 > focal_pos0 - flank_bp\n"
            "            and proj.primary_end0 < focal_pos0 + len(focal_ref_u) + flank_bp\n"
            "        ):"
        ),
        tests=(
            "tests/mapping/test_alt_contig_projection.py"
            "::test_unit_gapped_multihit_partial_flank_wrong_strand_mismatch_rejected",
        ),
    ),
    MutantSpec(
        mutant_id="alt_projection_multihit_fail_closed",
        rel_path="src/wasp2/alt_projection.py",
        description="Disable fail-closed poisoning of multi-hit ALT contigs",
        original=(
            "            if qname in records:\n"
            "                # Multi-hit ALT contig: fail closed!\n"
            "                ambiguous.add(qname)\n"
            "                continue"
        ),
        mutated=(
            "            if qname in records:\n"
            "                # Multi-hit ALT contig: mutated to ignore!\n"
            "                continue"
        ),
        tests=(
            "tests/mapping/test_alt_contig_projection.py"
            "::test_unit_gapped_multihit_partial_flank_wrong_strand_mismatch_rejected",
        ),
    ),
    MutantSpec(
        mutant_id="alt_projection_reverse_strand_rc",
        rel_path="src/wasp2/alt_projection.py",
        description="Invert reverse-strand orientation check before exact sequence verification",
        original="        if proj.is_reverse:\n            u = _rc_seq(u)",
        mutated="        if not proj.is_reverse:\n            u = _rc_seq(u)",
        tests=(
            "tests/mapping/test_alt_contig_projection.py"
            "::test_unit_true_alt_forward_and_reverse_projection",
        ),
    ),
    MutantSpec(
        mutant_id="combinatorics_sweep_line_hi_chain",
        rel_path="src/wasp2/combinatorics_indels.py",
        description="Break chained boundary-straddling deletion loop at win_hi0",
        original=(
            "        while True:\n"
            "            i_hi = b_right(pref_max_end0, win_hi0, search_lo)\n"
            "            if i_hi < n_sites and pos0_arr[i_hi] < win_hi0:\n"
            "                win_hi0 = end0_arr[i_hi]\n"
            "                search_lo = i_hi + 1\n"
            "            else:\n"
            "                break"
        ),
        mutated=(
            "        for _ in (0,):\n"
            "            i_hi = b_right(pref_max_end0, win_hi0, search_lo)\n"
            "            if i_hi < n_sites and pos0_arr[i_hi] < win_hi0:\n"
            "                win_hi0 = end0_arr[i_hi]\n"
            "                search_lo = i_hi + 1"
        ),
        tests=(
            "tests/test_stress_and_extremes.py::test_indexed_window_expand_and_slice_matches_oracle",
        ),
    ),
    MutantSpec(
        mutant_id="combinatorics_max_indel_len_bound",
        rel_path="src/wasp2/combinatorics_indels.py",
        description="Drop upper >20 bp fail-closed bound in validate_max_indel_len",
        original="    if val < 1 or val > MAX_SUPPORTED_INDEL_LEN:",
        mutated="    if val < 1:",
        tests=(
            "tests/test_stress_and_extremes.py::test_combinatorics_boundary_guards_fail_closed",
        ),
    ),
    MutantSpec(
        mutant_id="analysis_context_offset_mutual_exclusion",
        rel_path="src/analysis/run_analysis.py",
        description="Disable capture-offset mutual exclusion guard under context calibration",
        original=(
            "    if experimental_context_calibration:\n"
            "        if (\n"
            '            norm_offset_mode != "none"\n'
            "            or capture_offset_file is not None\n"
            "            or capture_offset_value is not None\n"
            "        ):"
        ),
        mutated=(
            "    if experimental_context_calibration:\n"
            "        if (\n"
            "            False\n"
            "            and capture_offset_file is not None\n"
            "            and capture_offset_value is not None\n"
            "        ):"
        ),
        tests=(
            "tests/analysis/test_context_bb_and_capture_offset_guard.py"
            "::test_context_bb_and_capture_offset_are_strictly_mutually_exclusive",
        ),
    ),
)


def _select_mutants(raw_targets: list[str] | None) -> list[MutantSpec]:
    if not raw_targets:
        return list(MUTANT_SPECS)
    requested: list[str] = []
    for item in raw_targets:
        for tok in item.split(","):
            tok_s = tok.strip()
            if tok_s:
                requested.append(tok_s)
    by_id = {m.mutant_id: m for m in MUTANT_SPECS}
    unknown = [tid for tid in requested if tid not in by_id]
    if unknown:
        valid = ", ".join(by_id)
        raise ValueError(f"Unknown mutant target(s): {', '.join(unknown)}. Valid targets: {valid}")
    seen: set[str] = set()
    selected: list[MutantSpec] = []
    for tid in requested:
        if tid not in seen:
            selected.append(by_id[tid])
            seen.add(tid)
    return selected


def validate_mutant_spec(spec: MutantSpec, repo_root: Path = ROOT) -> tuple[bool, str, str | None]:
    """Validate that a mutant target uniquely matches and parses as valid Python AST."""
    src_path = repo_root / spec.rel_path
    if not src_path.is_file():
        return False, f"target file not found: {spec.rel_path}", None

    source = src_path.read_text(encoding="utf-8")
    occurrences = source.count(spec.original)
    if occurrences != 1:
        return (
            False,
            f"expected exactly 1 occurrence of target snippet in {spec.rel_path}, found {occurrences}",
            None,
        )

    mutated_source = source.replace(spec.original, spec.mutated, 1)
    if mutated_source == source:
        return False, f"mutation produced identical source for {spec.mutant_id}", None

    try:
        ast.parse(mutated_source, filename=spec.rel_path)
    except SyntaxError as exc:
        return False, f"mutated source has syntax error: {exc}", None

    for nodeid in spec.tests:
        test_file = nodeid.split("::", 1)[0]
        if not (repo_root / test_file).is_file():
            return False, f"test file not found: {test_file}", None

    return True, "ok", mutated_source


def _copy_pure_python_src(repo_root: Path, dest_src: Path) -> None:
    """Copy pure-Python packages from ``src/`` without shadowing compiled ``wasp2_rust``."""
    src_root = repo_root / "src"
    dest_src.mkdir(parents=True, exist_ok=True)
    for pkg in PURE_PYTHON_PACKAGES:
        pkg_src = src_root / pkg
        if pkg_src.is_dir():
            shutil.copytree(
                pkg_src,
                dest_src / pkg,
                ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.pyo"),
            )


def _run_single_mutant(
    spec: MutantSpec,
    *,
    repo_root: Path,
    timeout_s: int,
) -> dict[str, Any]:
    ok, msg, mutated_source = validate_mutant_spec(spec, repo_root=repo_root)
    if not ok or mutated_source is None:
        return {
            "id": spec.mutant_id,
            "file": spec.rel_path,
            "description": spec.description,
            "tests": list(spec.tests),
            "status": "error",
            "reason": msg,
            "exit_code": None,
            "duration_s": 0.0,
        }

    t0 = time.monotonic()
    with tempfile.TemporaryDirectory(prefix=f"wasp2_mut_{spec.mutant_id}_") as tmp_dir:
        tmp_src = Path(tmp_dir) / "src"
        _copy_pure_python_src(repo_root, tmp_src)

        rel_under_src = Path(spec.rel_path).relative_to("src")
        mutated_file = tmp_src / rel_under_src
        mutated_file.write_text(mutated_source, encoding="utf-8")

        env = os.environ.copy()
        existing_pp = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = f"{tmp_src}{os.pathsep}{existing_pp}" if existing_pp else str(tmp_src)
        env["PYTHONDONTWRITEBYTECODE"] = "1"

        cmd = [
            sys.executable,
            "-m",
            "pytest",
            "-q",
            "-x",
            "--no-header",
            "--tb=short",
            "-o",
            "addopts=",
            *spec.tests,
        ]
        try:
            proc = subprocess.run(
                cmd,
                cwd=str(repo_root),
                env=env,
                capture_output=True,
                text=True,
                timeout=timeout_s,
            )
            elapsed = round(time.monotonic() - t0, 3)
        except subprocess.TimeoutExpired:
            elapsed = round(time.monotonic() - t0, 3)
            return {
                "id": spec.mutant_id,
                "file": spec.rel_path,
                "description": spec.description,
                "tests": list(spec.tests),
                "status": "error",
                "reason": f"pytest timed out after {timeout_s}s",
                "exit_code": None,
                "duration_s": elapsed,
            }

        if proc.returncode == 1:
            status = "killed"
            reason = "targeted test failed on mutant"
        elif proc.returncode == 0:
            status = "survived"
            reason = "targeted test unexpectedly passed on mutant"
        else:
            status = "error"
            tail = (proc.stdout + "\n" + proc.stderr).strip().splitlines()[-8:]
            reason = f"pytest exited with code {proc.returncode}: {' | '.join(tail)}"

        return {
            "id": spec.mutant_id,
            "file": spec.rel_path,
            "description": spec.description,
            "tests": list(spec.tests),
            "status": status,
            "reason": reason,
            "exit_code": proc.returncode,
            "duration_s": elapsed,
        }


def _run_rust_mutants(*, repo_root: Path, dry_run: bool, timeout_s: int) -> dict[str, Any]:
    cargo_mutants = shutil.which("cargo-mutants")
    rust_dir = repo_root / "rust"
    targets = [f"rust/{rel}" for rel in RUST_MUTANT_FILES]
    if cargo_mutants is None:
        return {
            "status": "skipped",
            "reason": "cargo-mutants is not installed on PATH",
            "targets": targets,
        }
    if not rust_dir.is_dir():
        return {
            "status": "skipped",
            "reason": "rust/ directory not found",
            "targets": targets,
        }
    if dry_run:
        return {
            "status": "validated",
            "reason": f"cargo-mutants available at {cargo_mutants}",
            "targets": targets,
        }

    cmd = ["cargo", "mutants", "--no-shuffle"]
    for rel in RUST_MUTANT_FILES:
        cmd.extend(["--file", rel])
    t0 = time.monotonic()
    try:
        proc = subprocess.run(
            cmd,
            cwd=str(rust_dir),
            capture_output=True,
            text=True,
            timeout=timeout_s,
        )
        elapsed = round(time.monotonic() - t0, 3)
    except subprocess.TimeoutExpired:
        return {
            "status": "error",
            "reason": f"cargo mutants timed out after {timeout_s}s",
            "targets": targets,
            "exit_code": None,
            "duration_s": round(time.monotonic() - t0, 3),
        }

    return {
        "status": "passed" if proc.returncode == 0 else "failed",
        "exit_code": proc.returncode,
        "targets": targets,
        "duration_s": elapsed,
        "output_tail": (proc.stdout + "\n" + proc.stderr).strip().splitlines()[-15:],
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--targets",
        action="append",
        help="Comma-separated or repeatable mutant IDs to run (default: all configured mutants)",
    )
    parser.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Optional path to write the structured JSON mutation report",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Validate all mutant target patterns and AST syntax without running pytest",
    )
    parser.add_argument(
        "--fail-on-survivor",
        action="store_true",
        help="Exit non-zero if any mutant survives or errors",
    )
    parser.add_argument(
        "--rust-mutants",
        action="store_true",
        help="Also run cargo-mutants on Rust analysis/competitor_filter if installed",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=60,
        help="Per-mutant pytest timeout in seconds (default: 60)",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        selected = _select_mutants(args.targets)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    records: list[dict[str, Any]] = []
    if args.dry_run:
        valid_count = 0
        for spec in selected:
            ok, msg, _ = validate_mutant_spec(spec, repo_root=ROOT)
            if ok:
                valid_count += 1
            records.append(
                {
                    "id": spec.mutant_id,
                    "file": spec.rel_path,
                    "description": spec.description,
                    "tests": list(spec.tests),
                    "status": "validated" if ok else "invalid",
                    "reason": msg,
                }
            )
        rust_info = (
            _run_rust_mutants(repo_root=ROOT, dry_run=True, timeout_s=args.timeout)
            if args.rust_mutants
            else None
        )
        report: dict[str, Any] = {
            "mode": "dry_run",
            "mutants_total": len(selected),
            "validated": valid_count,
            "invalid": len(selected) - valid_count,
            "killed": 0,
            "survived": 0,
            "errored": len(selected) - valid_count,
            "kill_rate": None,
            "mutants": records,
            "rust_mutants": rust_info,
        }
        if args.json_out is not None:
            args.json_out.parent.mkdir(parents=True, exist_ok=True)
            args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(
            f"Dry-run validated {valid_count}/{len(selected)} mutant targets"
            + ("" if valid_count == len(selected) else " (ERRORS FOUND)")
        )
        for rec in records:
            print(f"  [{rec['status'].upper():9s}] {rec['id']} ({rec['file']}): {rec['reason']}")
        return 0 if valid_count == len(selected) else 1

    for spec in selected:
        records.append(_run_single_mutant(spec, repo_root=ROOT, timeout_s=args.timeout))

    killed = sum(1 for r in records if r["status"] == "killed")
    survived = sum(1 for r in records if r["status"] == "survived")
    errored = sum(1 for r in records if r["status"] == "error")
    total = len(records)
    kill_rate = round(killed / total, 6) if total > 0 else 1.0

    rust_info = (
        _run_rust_mutants(repo_root=ROOT, dry_run=False, timeout_s=max(args.timeout, 300))
        if args.rust_mutants
        else None
    )

    report = {
        "mode": "live",
        "mutants_total": total,
        "killed": killed,
        "survived": survived,
        "errored": errored,
        "kill_rate": kill_rate,
        "mutants": records,
        "rust_mutants": rust_info,
    }

    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(
        f"Mutation checks complete: {killed}/{total} killed "
        f"({kill_rate * 100:.1f}%), {survived} survived, {errored} errored"
    )
    for rec in records:
        print(
            f"  [{rec['status'].upper():8s}] {rec['id']} ({rec['file']}, {rec['duration_s']:.2f}s)"
        )
    if rust_info is not None:
        print(f"  [RUST    ] status={rust_info['status']} ({rust_info.get('reason', '')})")

    if args.fail_on_survivor and (survived > 0 or errored > 0):
        return 1
    if (
        args.fail_on_survivor
        and rust_info is not None
        and rust_info.get("status") in {"failed", "error"}
    ):
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
