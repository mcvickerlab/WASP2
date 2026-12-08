"""Benchmark completion requires measurements, not only a successful pytest exit."""

import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest


@pytest.mark.parametrize(
    "measurements,returncode,success",
    [([], 0, False), ([{"name": "native"}], 0, True), ([{"name": "native"}], 1, False)],
)
def test_benchmark_runner_requires_actual_measurements(
    tmp_path, monkeypatch, measurements, returncode, success
):
    path = Path(__file__).parent / "benchmarks/run_benchmarks.py"
    spec = importlib.util.spec_from_file_location("benchmark_runner", path)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    monkeypatch.setattr(runner, "get_project_root", lambda: tmp_path)

    def invoke(command, **kwargs):
        assert command[:3] == [sys.executable, "-m", "pytest"]
        destination = Path(command[command.index("--benchmark-json") + 1])
        destination.write_text(json.dumps({"benchmarks": measurements}))
        return SimpleNamespace(returncode=returncode)

    monkeypatch.setattr(runner.subprocess, "run", invoke)
    observed, results = runner.run_pytest_benchmarks(groups=["archive_parity"])
    assert observed is success
    assert results.is_file()


def test_benchmark_runner_rejects_unknown_group_without_running(tmp_path, monkeypatch):
    path = Path(__file__).parent / "benchmarks/run_benchmarks.py"
    spec = importlib.util.spec_from_file_location("benchmark_runner", path)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    monkeypatch.setattr(runner, "get_project_root", lambda: tmp_path)
    monkeypatch.setattr(runner.subprocess, "run", lambda *a, **k: pytest.fail("must not run"))
    assert runner.run_pytest_benchmarks(groups=["typo"]) == (False, None)
