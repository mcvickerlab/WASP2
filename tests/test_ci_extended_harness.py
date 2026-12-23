"""Fast routine-CI harness tests for CI-C extended stress and mutation tooling."""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
MUTATION_SCRIPT = ROOT / "scripts" / "run_mutation_checks.py"
WORKFLOW_PATH = ROOT / ".github" / "workflows" / "ci-extended.yml"
CI_WORKFLOW_PATH = ROOT / ".github" / "workflows" / "ci.yml"

SHA_PINNED_USES_RE = re.compile(r"^[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+@[0-9a-f]{40}$")


def _parse_workflow_yaml(text: str) -> dict[str, Any]:
    """Parse workflow YAML with PyYAML when installed, else a strict stdlib structural parser."""
    try:
        import yaml  # type: ignore[import-not-found]
    except ImportError:
        yaml = None

    if yaml is not None:
        parsed = yaml.safe_load(text)
        assert isinstance(parsed, dict)
        return parsed

    # Strict stdlib fallback for GitHub Actions workflow YAML (validates indentation & key/value shape)
    lines = text.splitlines()
    for lineno, raw in enumerate(lines, start=1):
        assert "\t" not in raw, f"Tab character found in YAML at line {lineno}"

    def _strip_comment(val: str) -> str:
        in_single = False
        in_double = False
        for i, ch in enumerate(val):
            if ch == "'" and not in_double:
                in_single = not in_single
            elif ch == '"' and not in_single:
                in_double = not in_double
            elif ch == "#" and not in_single and not in_double:
                if i == 0 or val[i - 1].isspace():
                    return val[:i].strip()
        return val.strip()

    def _scalar(val: str) -> Any:
        s = _strip_comment(val)
        if s in {"true", "True"}:
            return True
        if s in {"false", "False"}:
            return False
        if (s.startswith('"') and s.endswith('"')) or (s.startswith("'") and s.endswith("'")):
            return s[1:-1]
        if re.fullmatch(r"-?\d+", s):
            return int(s)
        return s

    # Extract top-level sections and key nested maps needed for strict workflow validation.
    top: dict[str, Any] = {}
    i = 0
    n = len(lines)

    def _parse_block(start_idx: int, min_indent: int) -> tuple[Any, int]:
        idx = start_idx
        while idx < n and (not lines[idx].strip() or lines[idx].lstrip().startswith("#")):
            idx += 1
        if idx >= n:
            return {}, idx
        first_indent = len(lines[idx]) - len(lines[idx].lstrip(" "))
        if first_indent < min_indent:
            return {}, idx
        is_list = lines[idx].lstrip(" ").startswith("- ")
        if is_list:
            items: list[Any] = []
            while idx < n:
                raw = lines[idx]
                if not raw.strip() or raw.lstrip().startswith("#"):
                    idx += 1
                    continue
                indent = len(raw) - len(raw.lstrip(" "))
                if indent < first_indent:
                    break
                if indent > first_indent:
                    idx += 1
                    continue
                stripped = raw.lstrip(" ")
                assert stripped.startswith("- "), f"Expected list item at line {idx + 1}: {raw!r}"
                rest = stripped[2:].strip()
                if ":" in rest and not rest.startswith(('"', "'")):
                    k, v = rest.split(":", 1)
                    entry: dict[str, Any] = {}
                    v_clean = _strip_comment(v)
                    if v_clean in {"|", ">"}:
                        idx += 1
                        block_lines = []
                        while idx < n:
                            braw = lines[idx]
                            if braw.strip() and (len(braw) - len(braw.lstrip(" "))) <= first_indent:
                                break
                            block_lines.append(braw)
                            idx += 1
                        entry[k.strip()] = "\n".join(block_lines)
                    elif v_clean == "":
                        sub, idx = _parse_block(idx + 1, first_indent + 2)
                        entry[k.strip()] = sub
                    else:
                        entry[k.strip()] = _scalar(v)
                        idx += 1
                    # Parse sibling keys belonging to this list-item mapping
                    while idx < n:
                        nraw = lines[idx]
                        if not nraw.strip() or nraw.lstrip().startswith("#"):
                            idx += 1
                            continue
                        nindent = len(nraw) - len(nraw.lstrip(" "))
                        if nindent <= first_indent:
                            break
                        sub_map, idx = _parse_block(idx, nindent)
                        if isinstance(sub_map, dict):
                            entry.update(sub_map)
                    items.append(entry)
                else:
                    items.append(_scalar(rest))
                    idx += 1
            return items, idx

        mapping: dict[str, Any] = {}
        while idx < n:
            raw = lines[idx]
            if not raw.strip() or raw.lstrip().startswith("#"):
                idx += 1
                continue
            indent = len(raw) - len(raw.lstrip(" "))
            if indent < first_indent:
                break
            if indent > first_indent:
                idx += 1
                continue
            stripped = raw.lstrip(" ")
            assert ":" in stripped, f"Expected key: value at line {idx + 1}: {raw!r}"
            key, val = stripped.split(":", 1)
            key = key.strip()
            val_clean = _strip_comment(val)
            if val_clean in {"|", ">"}:
                idx += 1
                block_lines = []
                while idx < n:
                    braw = lines[idx]
                    if braw.strip() and (len(braw) - len(braw.lstrip(" "))) <= first_indent:
                        break
                    block_lines.append(braw)
                    idx += 1
                mapping[key] = "\n".join(block_lines)
            elif val_clean == "":
                sub, idx = _parse_block(idx + 1, first_indent + 1)
                mapping[key] = sub
            else:
                mapping[key] = _scalar(val)
                idx += 1
        return mapping, idx

    parsed_top, _ = _parse_block(i, 0)
    assert isinstance(parsed_top, dict)
    top.update(parsed_top)
    return top


def test_mutation_checks_dry_run_validates_all_targets(tmp_path: Path) -> None:
    """Dry-run catches stale pattern/line drift in routine PR CI without running pytest."""
    report_path = tmp_path / "dry_run_report.json"
    proc = subprocess.run(
        [
            sys.executable,
            str(MUTATION_SCRIPT),
            "--dry-run",
            "--rust-mutants",
            "--json-out",
            str(report_path),
        ],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr
    assert report_path.is_file()

    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["mode"] == "dry_run"
    assert report["mutants_total"] >= 4
    assert report["validated"] == report["mutants_total"]
    assert report["invalid"] == 0
    assert all(m["status"] == "validated" for m in report["mutants"])
    assert report["rust_mutants"] is not None
    assert report["rust_mutants"]["status"] in {"skipped", "validated"}

    bad_proc = subprocess.run(
        [sys.executable, str(MUTATION_SCRIPT), "--dry-run", "--targets", "nonexistent_mutant_id"],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    assert bad_proc.returncode == 2


def test_mutation_checks_live_kills_target_without_mutating_repo(tmp_path: Path) -> None:
    """Live execution of a surgical mutant kills it cleanly in an isolated TemporaryDirectory."""
    target_src = ROOT / "src" / "wasp2" / "combinatorics_indels.py"
    sha_before = hashlib.sha256(target_src.read_bytes()).hexdigest()

    report_path = tmp_path / "live_report.json"
    proc = subprocess.run(
        [
            sys.executable,
            str(MUTATION_SCRIPT),
            "--targets",
            "combinatorics_max_indel_len_bound",
            "--fail-on-survivor",
            "--json-out",
            str(report_path),
        ],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
        check=False,
    )
    sha_after = hashlib.sha256(target_src.read_bytes()).hexdigest()
    assert sha_after == sha_before, "Mutation runner modified the repository working tree!"

    assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr
    report = json.loads(report_path.read_text(encoding="utf-8"))
    assert report["mode"] == "live"
    assert report["mutants_total"] == 1
    assert report["killed"] == 1
    assert report["survived"] == 0
    assert report["errored"] == 0
    assert report["kill_rate"] == 1.0
    assert report["mutants"][0]["status"] == "killed"


def test_ci_extended_workflow_structure_and_security_contract() -> None:
    """Verify ci-extended.yml parses cleanly, pins all actions by SHA, and avoids PR triggers."""
    assert WORKFLOW_PATH.is_file(), f"Missing workflow: {WORKFLOW_PATH}"
    text = WORKFLOW_PATH.read_text(encoding="utf-8")
    doc = _parse_workflow_yaml(text)

    # Top-level permissions must be strictly least-privilege contents: read
    assert doc.get("permissions") == {"contents": "read"}

    # Triggers MUST ONLY be schedule and workflow_dispatch (never pull_request or push)
    triggers = doc.get("on") if "on" in doc else doc.get(True)
    assert isinstance(triggers, dict), f"Missing 'on' triggers block in {WORKFLOW_PATH}"
    assert set(triggers.keys()) == {"schedule", "workflow_dispatch"}
    assert "pull_request" not in triggers
    assert "push" not in triggers

    schedule = triggers["schedule"]
    assert isinstance(schedule, list) and len(schedule) >= 1
    assert any(
        isinstance(entry, dict) and str(entry.get("cron", "")).strip().endswith(" 0")
        for entry in schedule
    ), f"Expected weekly Sunday UTC cron schedule, got {schedule!r}"

    wd_inputs = triggers["workflow_dispatch"].get("inputs", {})
    assert "stress_scale" in wd_inputs

    # Validate jobs, timeouts, checkout persist-credentials, and SHA-pinned actions
    jobs = doc.get("jobs")
    assert isinstance(jobs, dict)
    assert {"stress-and-extremes", "mutation-checks"}.issubset(set(jobs.keys()))

    ci_text = CI_WORKFLOW_PATH.read_text(encoding="utf-8")
    ci_uses_pins = set(
        re.findall(r"uses:\s*([A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+@[0-9a-f]{40})", ci_text)
    )

    all_uses_lines = re.findall(r"^\s*-?\s*uses:\s*([^\n]+)$", text, flags=re.MULTILINE)
    assert all_uses_lines, "Expected at least one action 'uses:' reference"
    for raw_uses in all_uses_lines:
        action_ref = raw_uses.split("#", 1)[0].strip()
        assert SHA_PINNED_USES_RE.match(action_ref), f"Unpinned action reference: {raw_uses!r}"
        assert "#" in raw_uses, f"Expected version comment on pinned action: {raw_uses!r}"
        assert action_ref in ci_uses_pins, (
            f"Action pin {action_ref!r} does not match pinned SHAs in .github/workflows/ci.yml"
        )

    for job_name, job in jobs.items():
        assert isinstance(job, dict)
        timeout = job.get("timeout-minutes")
        assert isinstance(timeout, int) and 0 < timeout <= 90, (
            f"Job {job_name!r} missing bounded timeout-minutes: {timeout!r}"
        )
        steps = job.get("steps", [])
        assert isinstance(steps, list) and steps
        checkout_steps = [
            s
            for s in steps
            if isinstance(s, dict) and str(s.get("uses", "")).startswith("actions/checkout@")
        ]
        assert checkout_steps, f"Job {job_name!r} has no actions/checkout step"
        for step in checkout_steps:
            with_cfg = step.get("with", {})
            assert with_cfg.get("persist-credentials") is False, (
                f"Job {job_name!r} checkout step must set persist-credentials: false"
            )

    # Verify required job commands and artifact retention
    assert "WASP2_STRESS_SCALE" in text
    assert "tests/test_stress_and_extremes.py" in text
    assert "tests/test_scientific_properties.py" in text
    assert "scripts/run_mutation_checks.py" in text
    assert "--fail-on-survivor" in text
    assert "mutation-report.json" in text
    assert "retention-days: 14" in text
