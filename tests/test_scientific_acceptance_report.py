"""Unit tests for CI-D scientific acceptance & performance regression reporting."""

from __future__ import annotations

import importlib.util
import json
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = ROOT / "scripts" / "scientific_acceptance_report.py"
CONTRACT_PATH = ROOT / "tests" / "data" / "perf_baseline_contract.json"
WORKFLOW_PATH = ROOT / ".github" / "workflows" / "acceptance-report.yml"
CI_WORKFLOW_PATH = ROOT / ".github" / "workflows" / "ci.yml"

EXPECTED_BENCHMARKS = (
    "vcf_sweep_line_windowing",
    "single_dispersion_centered",
    "linear_dispersion_bounded",
    "alt_projection_lookup",
)


def _load_reporter_module() -> Any:
    spec = importlib.util.spec_from_file_location("scientific_acceptance_report", SCRIPT_PATH)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _parse_workflow_yaml(text: str) -> dict[str, Any]:
    """Parse workflow YAML via PyYAML when installed, else validate structure via stdlib."""
    if importlib.util.find_spec("yaml") is not None:
        import yaml

        loaded = yaml.safe_load(text)
        assert isinstance(loaded, dict), "Workflow YAML root must be a mapping"
        # PyYAML 1.1 loads bare `on:` as boolean True; normalize to "on".
        if True in loaded and "on" not in loaded:
            loaded["on"] = loaded.pop(True)
        return loaded

    # Strict stdlib YAML-subset check for environments without optional PyYAML.
    assert "\t" not in text, "Workflow YAML must not contain literal tab characters"
    lines = text.splitlines()
    top_sections: dict[str, list[str]] = {}
    current_key: str | None = None
    in_block_scalar_indent: int | None = None

    for lineno, raw in enumerate(lines, start=1):
        stripped = raw.strip()
        if not stripped or stripped.startswith("#"):
            continue
        indent = len(raw) - len(raw.lstrip(" "))
        if in_block_scalar_indent is not None:
            if indent > in_block_scalar_indent:
                assert current_key is not None
                top_sections[current_key].append(raw)
                continue
            in_block_scalar_indent = None

        if indent == 0:
            match = re.match(r"^([A-Za-z0-9_-]+):\s*(.*)$", raw)
            assert match is not None, f"Invalid top-level YAML line {lineno}: {raw!r}"
            current_key = match.group(1)
            top_sections[current_key] = [match.group(2)] if match.group(2) else []
        else:
            assert current_key is not None, f"Unexpected indented line {lineno}: {raw!r}"
            top_sections[current_key].append(raw)
            if stripped.endswith("|") or stripped.endswith(">"):
                in_block_scalar_indent = indent

    on_keys: dict[str, Any] = {}
    for line in top_sections.get("on", []):
        m2 = re.match(r"^  ([A-Za-z0-9_-]+):\s*(.*)$", line)
        if m2:
            on_keys[m2.group(1)] = m2.group(2) or True

    perms: dict[str, str] = {}
    for line in top_sections.get("permissions", []):
        mp = re.match(r"^  ([A-Za-z0-9_-]+):\s*(\S+)\s*$", line)
        assert mp is not None, f"Invalid permission entry: {line!r}"
        perms[mp.group(1)] = mp.group(2)

    return {
        "name": top_sections.get("name", [""])[0],
        "on": on_keys,
        "permissions": perms,
        "jobs": top_sections.get("jobs", []),
    }


def test_acceptance_report_skip_gate_passes_and_matches_schema(tmp_path: Path) -> None:
    json_out = tmp_path / "acceptance-report.json"
    md_out = tmp_path / "acceptance-summary.md"

    completed = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--contract",
            str(CONTRACT_PATH),
            "--skip-gate",
            "--json-out",
            str(json_out),
            "--markdown-out",
            str(md_out),
            "--fail-on-regression",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert json_out.is_file()
    assert md_out.is_file()

    report = json.loads(json_out.read_text(encoding="utf-8"))
    assert report["schema_version"] == "1.0"
    assert report["contract_schema_version"] == "1.0"
    assert report["overall_status"] == "pass"
    assert report["regressions"] == []
    assert isinstance(report["timestamp_utc"], str) and "T" in report["timestamp_utc"]
    assert isinstance(report["git_sha"], str) and len(report["git_sha"]) >= 7
    assert isinstance(report["python_version"], str) and report["python_version"]
    assert isinstance(report["platform"], str) and report["platform"]
    assert isinstance(report["wasp2_version"], str) and report["wasp2_version"]
    assert isinstance(report["research_linear_enabled"], bool)

    gate = report["gate"]
    assert gate["skipped"] is True
    assert gate["status"] == "skipped"
    assert gate["exit_code"] is None
    assert gate["duration_s"] == 0.0

    benchmarks = report["benchmarks"]
    assert tuple(benchmarks.keys()) == EXPECTED_BENCHMARKS
    for name in EXPECTED_BENCHMARKS:
        entry = benchmarks[name]
        assert entry["status"] == "pass", f"Benchmark {name} failed: {entry}"
        assert entry["failures"] == []
        assert entry["median_ms"] > 0.0
        assert entry["min_ms"] > 0.0
        assert entry["min_ms"] <= entry["median_ms"] <= entry["ceiling_ms"]
        assert 0.0 <= entry["peak_tracemalloc_mib"] <= entry["ceiling_mib"]

    markdown = md_out.read_text(encoding="utf-8")
    assert "# WASP2 Scientific Acceptance & Performance Report" in markdown
    assert "**Overall Status:** ✅ PASS" in markdown
    assert "## Reproducibility Metadata" in markdown
    assert "## Scientific Acceptance Gate" in markdown
    assert "## Micro-Benchmark Performance" in markdown
    assert "⏭️ SKIPPED" in markdown
    assert "## Regressions Detected" not in markdown
    for name in EXPECTED_BENCHMARKS:
        assert f"`{name}`" in markdown


def test_acceptance_report_live_research_linear_enabled_is_true(tmp_path: Path) -> None:
    import wasp2_rust

    if not hasattr(wasp2_rust, "research_linear_enabled"):
        pytest.skip("Installed wasp2_rust wheel predates research_linear_enabled() default")

    reporter = _load_reporter_module()
    report = reporter.generate_report(CONTRACT_PATH, skip_gate=True)
    assert report["research_linear_enabled"] is True


def test_acceptance_report_propagates_research_linear_flag() -> None:
    reporter = _load_reporter_module()
    enabled_mod = SimpleNamespace(research_linear_enabled=lambda: True, RESEARCH_LINEAR=True)
    disabled_mod = SimpleNamespace(research_linear_enabled=lambda: False, RESEARCH_LINEAR=False)
    assert reporter._detect_research_linear_enabled(enabled_mod) is True
    assert reporter._detect_research_linear_enabled(disabled_mod) is False


def test_acceptance_report_fails_on_tight_ceiling_regression(tmp_path: Path) -> None:
    contract = json.loads(CONTRACT_PATH.read_text(encoding="utf-8"))
    contract["benchmarks"]["vcf_sweep_line_windowing"]["max_median_ms"] = 0.0001
    tight_contract = tmp_path / "tight_contract.json"
    tight_contract.write_text(json.dumps(contract, indent=2), encoding="utf-8")

    json_out = tmp_path / "regression.json"
    md_out = tmp_path / "regression.md"
    completed = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_PATH),
            "--contract",
            str(tight_contract),
            "--skip-gate",
            "--json-out",
            str(json_out),
            "--markdown-out",
            str(md_out),
            "--fail-on-regression",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 1, completed.stdout + completed.stderr

    report = json.loads(json_out.read_text(encoding="utf-8"))
    assert report["overall_status"] == "fail"
    assert "vcf_sweep_line_windowing" in report["regressions"]
    failed_bench = report["benchmarks"]["vcf_sweep_line_windowing"]
    assert failed_bench["status"] == "fail"
    assert failed_bench["ceiling_ms"] == pytest.approx(0.0001)
    assert any("exceeded ceiling_ms" in msg for msg in failed_bench["failures"])

    markdown = md_out.read_text(encoding="utf-8")
    assert "**Overall Status:** ❌ FAIL" in markdown
    assert "## Regressions Detected" in markdown
    assert "`vcf_sweep_line_windowing`" in markdown
    assert "❌ FAIL" in markdown


def test_acceptance_report_workflow_security_and_triggers() -> None:
    raw = WORKFLOW_PATH.read_text(encoding="utf-8")
    parsed = _parse_workflow_yaml(raw)

    assert set(parsed["on"].keys()) == {"schedule", "workflow_dispatch"}
    assert "cron:" in raw
    assert parsed["permissions"] == {"contents": "read"}
    assert not re.search(r":\s*write\b", re.sub(r"#.*", "", raw))
    assert "timeout-minutes:" in raw
    assert "persist-credentials: false" in raw
    assert "retention-days: 30" in raw
    assert "scripts/scientific_acceptance_report.py" in raw
    assert "--fail-on-regression" in raw
    assert "GITHUB_STEP_SUMMARY" in raw

    # Every `uses:` action must be pinned to a full 40-hex commit SHA with a comment,
    # and match the exact action pins maintained in .github/workflows/ci.yml.
    ci_raw = CI_WORKFLOW_PATH.read_text(encoding="utf-8")
    ci_pins = set(re.findall(r"uses:\s*([^\n]+)", ci_raw))
    workflow_uses = re.findall(r"uses:\s*([^\n]+)", raw)
    assert workflow_uses, "Expected at least one uses: step in acceptance-report.yml"
    for spec in workflow_uses:
        cleaned = spec.strip()
        assert re.match(r"^[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+@[0-9a-f]{40}\s+#\s+\S+", cleaned), (
            f"Action is not SHA-pinned with version comment: {cleaned!r}"
        )
        assert cleaned in ci_pins, f"Action pin {cleaned!r} does not match ci.yml pins"
