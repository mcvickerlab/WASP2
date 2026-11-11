"""Publication guards must fail before changing files or uploading artifacts."""

import csv
import hashlib
import importlib.util
import io
import json
import os
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace
from urllib.error import HTTPError

import pytest

ROOT = Path(__file__).resolve().parents[1]


def test_public_installation_rejects_old_package_before_loading_native(monkeypatch):
    checker = load_script("public_install_check")
    monkeypatch.setenv("EXPECTED_WASP2_VERSION", "1.5.0")
    monkeypatch.setattr(checker.importlib.metadata, "version", lambda name: "1.4.1")
    monkeypatch.setattr(
        checker.importlib, "import_module", lambda name: pytest.fail("Loaded wrong package")
    )
    with pytest.raises(ValueError, match="expected 1.5.0"):
        checker.main()


def test_public_installation_rejects_missing_rust_extension(monkeypatch):
    checker = load_script("public_install_check")
    monkeypatch.setenv("EXPECTED_WASP2_VERSION", "1.5.0")
    monkeypatch.setattr(checker.importlib.metadata, "version", lambda name: "1.5.0")

    def missing(name):
        raise ImportError("Native extension unavailable")

    monkeypatch.setattr(checker.importlib, "import_module", missing)
    with pytest.raises(ImportError, match="Native extension"):
        checker.main()


@pytest.mark.parametrize("reported", ["1.4.0", "1.4.1rc1", "1.4.1.post1", "1.4.1+local"])
def test_public_installation_rejects_stale_cli_version(monkeypatch, reported):
    checker = load_script("public_install_check")
    monkeypatch.setenv("EXPECTED_WASP2_VERSION", "1.4.1")
    monkeypatch.setattr(checker.importlib.metadata, "version", lambda name: "1.4.1")
    monkeypatch.setattr(
        checker.importlib,
        "import_module",
        lambda name: SimpleNamespace(__file__="native.so", __version__="1.4.1"),
    )
    monkeypatch.setattr(
        checker.subprocess, "check_output", lambda *args, **kwargs: f"WASP2 {reported}"
    )
    with pytest.raises(ValueError, match="unexpected version"):
        checker.main()


@pytest.mark.parametrize("native_version", [None, "1.4.0", "1.5.0rc1"])
def test_public_installation_rejects_native_version_mismatch(monkeypatch, native_version):
    checker = load_script("public_install_check")
    monkeypatch.setenv("EXPECTED_WASP2_VERSION", "1.5.0")
    monkeypatch.setattr(checker.importlib.metadata, "version", lambda name: "1.5.0")
    monkeypatch.setattr(
        checker.importlib,
        "import_module",
        lambda name: SimpleNamespace(__file__="native.so", __version__=native_version),
    )
    monkeypatch.setattr(
        checker.subprocess, "run", lambda *a, **k: pytest.fail("Ran wrong native code")
    )
    with pytest.raises(ValueError, match="Native extension version"):
        checker.main()


@pytest.mark.parametrize("output", ["WASP2 1.5.0", "│ WASP2 │ 1.5.0 │"])
def test_public_installation_requires_functional_analysis_after_versions(monkeypatch, output):
    checker = load_script("public_install_check")
    monkeypatch.setenv("EXPECTED_WASP2_VERSION", "1.5.0")
    monkeypatch.setattr(checker.importlib.metadata, "version", lambda name: "1.5.0")
    monkeypatch.setattr(
        checker.importlib,
        "import_module",
        lambda name: SimpleNamespace(__file__="native.so", __version__="1.5.0"),
    )
    monkeypatch.setattr(checker.subprocess, "check_output", lambda *a, **k: output)
    monkeypatch.setattr(checker.subprocess, "run", lambda *a, **k: None)

    def broken_analysis(executable):
        assert Path(executable).name == "wasp2-analyze"
        raise RuntimeError("Native analysis failed")

    monkeypatch.setattr(checker, "verify_analysis", broken_analysis)
    with pytest.raises(RuntimeError, match="Native analysis failed"):
        checker.main()


@pytest.mark.parametrize(
    "damage", [None, "identity", "duplicate", "counts", "nonfinite", "range", "lrt", "pval"]
)
def test_public_installation_checks_independent_analysis_contract(tmp_path, damage):
    checker = load_script("public_install_check")
    row = {
        "region": "r1",
        "ref_count": "18",
        "alt_count": "2",
        "snp_count": "1",
        "mu": "0.5",
        "null_ll": "-10",
        "alt_ll": "-9",
        "lrt": "2",
        "pval": "0.15729920705028513",
        "fdr_pval": "0.15729920705028513",
    }
    if damage == "identity":
        row["region"] = "wrong"
    if damage == "counts":
        row["ref_count"] = "19"
    if damage == "nonfinite":
        row["mu"] = "nan"
    if damage == "range":
        row["fdr_pval"] = "2"
    if damage == "lrt":
        row["lrt"] = "3"
    if damage == "pval":
        row["pval"] = "0.5"
    path = tmp_path / "results.tsv"
    with path.open("w") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), delimiter="\t")
        writer.writeheader()
        writer.writerows([row, row] if damage == "duplicate" else [row])
    if damage is None:
        checker.verify_analysis_output(path, {"r1": (18, 2, 1)})
    else:
        with pytest.raises(ValueError):
            checker.verify_analysis_output(path, {"r1": (18, 2, 1)})


@pytest.mark.parametrize("qualified", [False, True])
def test_maintenance_qualifies_stable_before_using_modern_source_workflows(monkeypatch, qualified):
    resolver = load_script("maintenance_targets")
    monkeypatch.setattr(resolver, "git", lambda *args: "a" * 40)
    monkeypatch.setattr(resolver.subprocess, "run", lambda *args, **kwargs: None)
    monkeypatch.setattr(resolver, "qualifies_for_source_checks", lambda commit: qualified)
    response = json.dumps({"tag_name": "v1.4.1", "draft": False, "prerelease": False}).encode()
    monkeypatch.setattr(resolver, "urlopen", lambda *args, **kwargs: io.BytesIO(response))
    targets, version, status = resolver.resolve("mcvickerlab/WASP2", "unused")
    assert version == "1.4.1"
    assert status == ("supported" if qualified else "unsupported")
    assert [target["name"] for target in targets["include"]] == (
        ["development", "stable"] if qualified else ["development"]
    )


@pytest.mark.parametrize(
    "source,expected",
    [
        ("MAINTENANCE_CONTRACT = 1", True),
        ("MAINTENANCE_CONTRACT = 2", False),
        ("MAINTENANCE_CONTRACT = True", False),
        ("MAINTENANCE_CONTRACT = runtime()", False),
        ("import os", False),
        ("not valid syntax )", False),
    ],
)
def test_maintenance_source_contract_is_explicit(monkeypatch, source, expected):
    resolver = load_script("maintenance_targets")
    monkeypatch.setattr(resolver, "git", lambda *args: source)
    assert resolver.qualifies_for_source_checks("a" * 40) is expected


def test_maintenance_issue_reporting_is_disabled_without_configuration(monkeypatch):
    reporter = load_script("maintenance_failure")
    monkeypatch.delenv("WASP2_MAINTENANCE_ISSUES_ENABLED", raising=False)
    reporter.main()  # Requires no credentials, network calls or repository metadata.


def test_maintenance_failure_updates_existing_bot_issue_without_duplicate():
    reporter = load_script("maintenance_failure")
    calls = []

    def request(method, path, data=None):
        calls.append((method, path, data))
        if method == "GET":
            return [
                {
                    "number": 7,
                    "title": reporter.TITLE,
                    "body": reporter.MARKER,
                    "user": {"login": "github-actions[bot]"},
                }
            ]
        return {"number": 7}

    assert (
        reporter.report({"core": {"result": "failure"}}, request, "https://example.test/run") == 7
    )
    assert [call[0] for call in calls] == ["GET", "PATCH"]


def test_maintenance_failure_creates_only_one_issue_when_absent():
    reporter = load_script("maintenance_failure")
    calls = []

    def request(method, path, data=None):
        calls.append((method, path, data))
        return [] if method == "GET" else {"number": 8}

    assert (
        reporter.report({"core": {"result": "failure"}}, request, "https://example.test/run") == 8
    )
    assert [call[0] for call in calls] == ["GET", "POST"]


def test_maintenance_without_approved_release_still_checks_development(monkeypatch):
    resolver = load_script("maintenance_targets")
    monkeypatch.setattr(resolver, "git", lambda *args: "a" * 40)

    def absent(request, **kwargs):
        raise HTTPError(request.full_url, 404, "No published release", {}, None)

    monkeypatch.setattr(resolver, "urlopen", absent)
    targets, version, qualification = resolver.resolve("mcvickerlab/WASP2", "unused")
    assert version == ""
    assert qualification == "unavailable"
    assert targets == {
        "include": [{"name": "development", "sha": "a" * 40, "ref": "refs/heads/dev"}]
    }


def test_maintenance_does_not_hide_api_authentication_failure(monkeypatch):
    resolver = load_script("maintenance_targets")
    monkeypatch.setattr(resolver, "git", lambda *args: "a" * 40)

    def forbidden(request, **kwargs):
        raise HTTPError(request.full_url, 403, "Forbidden", {}, None)

    monkeypatch.setattr(resolver, "urlopen", forbidden)
    with pytest.raises(HTTPError):
        resolver.resolve("mcvickerlab/WASP2", "unused")


@pytest.mark.parametrize("draft,prerelease", [(True, False), (False, True)])
def test_maintenance_requires_a_published_stable_release(monkeypatch, draft, prerelease):
    resolver = load_script("maintenance_targets")
    monkeypatch.setattr(resolver, "git", lambda *args: "a" * 40)
    response = json.dumps({"tag_name": "v1.5.0", "draft": draft, "prerelease": prerelease}).encode()
    monkeypatch.setattr(resolver, "urlopen", lambda *args, **kwargs: io.BytesIO(response))
    with pytest.raises(ValueError, match="published stable"):
        resolver.resolve("mcvickerlab/WASP2", "unused")


@pytest.mark.parametrize(
    "event,branch,sha,status,conclusion",
    [
        ("pull_request", "master", "a" * 40, "completed", "success"),
        ("push", "dev", "a" * 40, "completed", "success"),
        ("push", "master", "b" * 40, "completed", "success"),
        ("push", "master", "a" * 40, "in_progress", None),
        ("push", "master", "a" * 40, "completed", "failure"),
    ],
)
def test_publication_gate_rejects_wrong_or_incomplete_validation(
    event, branch, sha, status, conclusion
):
    gate = load_script("release_gate")
    run = {
        "id": 1,
        "head_sha": sha,
        "event": event,
        "head_branch": branch,
        "path": ".github/workflows/ci.yml",
        "status": status,
        "conclusion": conclusion,
    }
    with pytest.raises(ValueError):
        gate.verify_run([run], "a" * 40, "ci.yml")


def test_publication_gate_does_not_reuse_success_before_failed_rerun():
    gate = load_script("release_gate")
    success = {
        "id": 1,
        "run_attempt": 1,
        "head_sha": "a" * 40,
        "event": "push",
        "head_branch": "master",
        "path": ".github/workflows/ci.yml",
        "status": "completed",
        "conclusion": "success",
    }
    assert gate.verify_run([success], "a" * 40, "ci.yml") == success
    with pytest.raises(ValueError):
        gate.verify_run(
            [success, {**success, "run_attempt": 2, "conclusion": "failure"}], "a" * 40, "ci.yml"
        )
    with pytest.raises(ValueError):
        gate.verify_run([], "a" * 40, "ci.yml")


def test_publication_gate_defaults_to_disabled(monkeypatch):
    gate = load_script("release_gate")
    monkeypatch.setenv("GITHUB_SHA", "a" * 40)
    monkeypatch.setenv("GITHUB_REPOSITORY", "mcvickerlab/WASP2")
    monkeypatch.delenv("WASP2_RELEASE_ENABLED", raising=False)
    with pytest.raises(ValueError, match="disabled"):
        gate.main()


def test_every_external_release_job_requires_publication_gate():
    workflow = (ROOT / ".github/workflows/release.yml").read_text()
    jobs = dict(re.findall(r"(?ms)^  ([a-z-]+):\n(.*?)(?=^  [a-z-]+:\n|\Z)", workflow))
    gate = jobs["publication-gate"]
    assert "environment: release" in gate
    assert "vars.WASP2_RELEASE_ENABLED == 'true'" in gate
    for job in [
        "attest-packages",
        "publish-pypi",
        "container",
        "singularity",
        "promote-container",
        "github-release",
    ]:
        assert re.search(r"needs: \[publication-gate,", jobs[job])
    assert "attestations: write" not in jobs["package"]
    assert "actions/attest@" not in jobs["package"]
    assert "attest-packages" in jobs["publish-pypi"]


def test_release_pull_requests_cannot_skip_metadata_or_test_only_changes():
    workflow = (ROOT / ".github/workflows/release.yml").read_text()
    trigger = workflow.split("  pull_request:\n", 1)[1].split("\nconcurrency:", 1)[0]
    assert "branches: [master, dev]" in trigger
    assert "paths:" not in trigger and "paths-ignore:" not in trigger


@pytest.fixture
def tested_package_bundle(tmp_path):
    packages = tmp_path / "packages"
    packages.mkdir()
    for name in ["wasp2-1.5.0-test.whl", "wasp2-1.5.0.tar.gz"]:
        (packages / name).write_bytes(name.encode())
    manifest = tmp_path / "SHA256SUMS.packages"
    manifest.write_text(
        "".join(
            f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path.name}\n"
            for path in sorted(packages.iterdir())
        )
    )
    return packages, manifest


def test_package_provenance_checks_the_exact_source_and_signer(monkeypatch, tested_package_bundle):
    gate = load_script("release_gate")
    commands = []
    monkeypatch.setattr(
        gate.subprocess, "run", lambda command, **kwargs: commands.append((command, kwargs))
    )
    packages, manifest = tested_package_bundle
    gate.verify_packages(packages, manifest, "a" * 40, "mcvickerlab/WASP2", "refs/tags/v1.5.0")
    assert len(commands) == 2
    for command, kwargs in commands:
        assert command[:3] == ["gh", "attestation", "verify"]
        assert Path(command[3]).parent == packages
        for option, value in {
            "--repo": "mcvickerlab/WASP2",
            "--signer-workflow": "mcvickerlab/WASP2/.github/workflows/release.yml",
            "--source-digest": "a" * 40,
            "--source-ref": "refs/tags/v1.5.0",
        }.items():
            assert command[command.index(option) + 1] == value
        assert "--deny-self-hosted-runners" in command
        assert kwargs["check"] is True


@pytest.mark.parametrize(
    "damage", ["bytes", "missing", "extra", "duplicate", "path", "empty", "symlink"]
)
def test_invalid_bundle_fails_before_attestation_lookup(monkeypatch, tested_package_bundle, damage):
    gate = load_script("release_gate")
    monkeypatch.setattr(
        gate.subprocess, "run", lambda *a, **k: pytest.fail("unverified bundle reached GitHub")
    )
    packages, manifest = tested_package_bundle
    artifact = sorted(packages.iterdir())[0]
    if damage == "bytes":
        artifact.write_bytes(b"changed after testing")
    elif damage == "missing":
        artifact.unlink()
    elif damage == "extra":
        (packages / "untested.whl").write_bytes(b"extra")
    elif damage == "duplicate":
        manifest.write_text(manifest.read_text() * 2)
    elif damage == "path":
        manifest.write_text(manifest.read_text().replace(artifact.name, "../" + artifact.name))
    elif damage == "empty":
        manifest.write_text("")
    else:
        target = packages.parent / "outside.whl"
        target.write_bytes(artifact.read_bytes())
        artifact.unlink()
        artifact.symlink_to(target)
    with pytest.raises(ValueError):
        gate.verify_packages(packages, manifest, "a" * 40, "mcvickerlab/WASP2", "refs/tags/v1.5.0")


def test_failed_signed_provenance_is_not_ignored(monkeypatch, tested_package_bundle):
    gate = load_script("release_gate")
    packages, manifest = tested_package_bundle

    def failure(command, **kwargs):
        raise subprocess.CalledProcessError(1, command)

    monkeypatch.setattr(gate.subprocess, "run", failure)
    with pytest.raises(subprocess.CalledProcessError):
        gate.verify_packages(packages, manifest, "a" * 40, "mcvickerlab/WASP2", "refs/tags/v1.5.0")


@pytest.mark.parametrize(
    "sha,repository,ref",
    [
        ("dev", "mcvickerlab/WASP2", "refs/tags/v1.5.0"),
        ("a" * 40, "../WASP2", "refs/tags/v1.5.0"),
        ("a" * 40, "mcvickerlab/WASP2", "refs/heads/dev"),
    ],
)
def test_package_verification_requires_immutable_release_identity(
    monkeypatch, tested_package_bundle, sha, repository, ref
):
    gate = load_script("release_gate")
    monkeypatch.setattr(
        gate.subprocess, "run", lambda *a, **k: pytest.fail("invalid identity reached GitHub")
    )
    packages, manifest = tested_package_bundle
    with pytest.raises(ValueError):
        gate.verify_packages(packages, manifest, sha, repository, ref)


def test_package_verification_precedes_pypi_staging():
    workflow = (ROOT / ".github/workflows/release.yml").read_text()
    upload = workflow.split("  publish-pypi:\n", 1)[1].split("\n  container:\n", 1)[0]
    assert upload.index("scripts/release_gate.py --packages") < upload.index(
        "scripts/prepare_pypi_upload.py"
    )
    assert "GH_TOKEN: ${{ github.token }}" in upload


def test_maintenance_docs_cannot_deploy_and_targets_are_explicit():
    docs = (ROOT / ".github/workflows/docs.yml").read_text()
    deploy = docs.split("  deploy:\n", 1)[1]
    assert "github.event_name == 'push'" in deploy
    assert "!inputs.source_ref" in deploy
    maintenance = (ROOT / ".github/workflows/maintenance.yml").read_text()
    resolver = (ROOT / "scripts/maintenance_targets.py").read_text()
    assert "origin/dev" in resolver and "refs/tags/" in resolver
    assert "releases/latest" in resolver and "--is-ancestor" in resolver
    assert "needs.resolve.outputs.stable_version != ''" in maintenance
    assert "docker push" not in maintenance


def test_export_verification_process_exits(tmp_path):
    """Export assertions must also finish normal threaded-library teardown."""
    pytest.importorskip("pyarrow")
    ad = pytest.importorskip("anndata")
    np = pytest.importorskip("numpy")
    pd = pytest.importorskip("pandas")
    sparse = pytest.importorskip("scipy.sparse")
    data = ad.AnnData(
        sparse.csr_matrix([[1], [1]]),
        obs=pd.DataFrame(index=["cellA-1", "cellB-1"]),
    )
    data.layers["ref"] = sparse.csr_matrix(np.array([[1], [0]]))
    data.layers["alt"] = sparse.csr_matrix(np.array([[0], [1]]))
    data.uns["feature"] = {"region": ["peak1"]}
    data.write_h5ad(tmp_path / "cells.h5ad")
    pd.DataFrame({"region": ["peak1"], "ref_count": [1], "pval": [0.5]}).to_csv(
        tmp_path / "phased.tsv", sep="\t", index=False
    )
    script = (ROOT / "scripts/container_smoke_test.sh").read_text()
    verifier = script.split("<<'PYSC'\n", 1)[1].split("\nPYSC", 1)[0]
    for _ in range(20):
        completed = subprocess.run(
            [sys.executable, "-u", "-", str(tmp_path)],
            input=verifier,
            text=True,
            capture_output=True,
            timeout=30,
            env={**os.environ, "WASP2_TEST_EXPORTS": "1"},
        )
        assert completed.returncode == 0, completed.stdout + completed.stderr
        assert "PASS: Zarr and Parquet export round trips" in completed.stdout
        assert "PASS: exact single-cell counts" in completed.stdout


def load_script(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("version", ["1.5.0banana", "1.5.0..", "1.5.0-rc.1", "01.5.0"])
def test_invalid_version_does_not_write(monkeypatch, version):
    release = load_script("release_version")
    monkeypatch.setattr(release, "write", lambda *args: pytest.fail("invalid version wrote files"))
    with pytest.raises(RuntimeError, match="invalid release version"):
        release.set_version(version, "2026-10-16")


def test_invalid_release_date_does_not_write(monkeypatch):
    release = load_script("release_version")
    monkeypatch.setattr(release, "write", lambda *args: pytest.fail("invalid date wrote files"))
    with pytest.raises(ValueError):
        release.set_version("1.5.0", "2026-02-30")


def test_publication_requires_matching_dated_metadata(monkeypatch):
    release = load_script("release_version")
    monkeypatch.setattr(release, "cargo_version", lambda: "1.5.0")
    files = {"CITATION.cff": 'version: "1.5.0"\n', "CHANGELOG.md": "## [Unreleased]\n"}
    monkeypatch.setattr(release, "read", files.__getitem__)
    assert release.check_release_metadata()
    files["CITATION.cff"] += 'date-released: "2026-10-16"\n'
    assert release.check_release_metadata()
    files["CHANGELOG.md"] = "## [1.5.0] - 2026-10-16\n"
    assert release.check_release_metadata() == []


@pytest.mark.parametrize("published", [False, True])
def test_pypi_resume_only_stages_missing_identical_artifacts(tmp_path, monkeypatch, published):
    upload = load_script("prepare_pypi_upload")
    packages = tmp_path / "packages"
    packages.mkdir()
    (packages / "wasp2-1.5.0.tar.gz").write_bytes(b"source")
    (packages / "wasp2-1.5.0.whl").write_bytes(b"wheel")
    if published:
        response = {
            "urls": [
                {
                    "filename": "wasp2-1.5.0.tar.gz",
                    "digests": {"sha256": hashlib.sha256(b"source").hexdigest()},
                }
            ]
        }
        monkeypatch.setattr(
            upload.urllib.request,
            "urlopen",
            lambda *a, **k: io.BytesIO(json.dumps(response).encode()),
        )
    else:

        def absent(*args, **kwargs):
            raise HTTPError("https://pypi.org", 404, "missing", {}, None)

        monkeypatch.setattr(upload.urllib.request, "urlopen", absent)
    destination = tmp_path / "upload"
    assert upload.stage(packages, destination, "1.5.0") == (1 if published else 2)
    assert (destination / "wasp2-1.5.0.whl").read_bytes() == b"wheel"
    assert (destination / "wasp2-1.5.0.tar.gz").exists() != published


def test_pypi_resume_refuses_different_bytes_before_staging(tmp_path, monkeypatch):
    upload = load_script("prepare_pypi_upload")
    packages = tmp_path / "packages"
    packages.mkdir()
    (packages / "wasp2.whl").write_bytes(b"different")
    response = {"urls": [{"filename": "wasp2.whl", "digests": {"sha256": "0" * 64}}]}
    monkeypatch.setattr(
        upload.urllib.request, "urlopen", lambda *a, **k: io.BytesIO(json.dumps(response).encode())
    )
    destination = tmp_path / "upload"
    with pytest.raises(ValueError, match="Published artifact differs"):
        upload.stage(packages, destination, "1.5.0")
    assert not destination.exists()


def test_sbom_cannot_pass_with_an_empty_inventory(tmp_path):
    inventory = load_script("check_sbom")
    path = tmp_path / "sbom.json"
    path.write_text('{"components": []}')
    with pytest.raises(ValueError, match="missing SBOM components"):
        inventory.check(path, ["wasp2", "rust-htslib"])
    path.write_text('{"components": [{"name": "wasp2"}, {"name": "rust-htslib"}]}')
    inventory.check(path, ["wasp2", "rust-htslib"])


def native_manifest(tmp_path):
    manifest = tmp_path / "native-sources.json"
    manifest.write_text(
        json.dumps(
            {
                "components": [
                    {
                        "name": name,
                        "version": "1.25",
                        "sha256": "a" * 64,
                        "url": f"https://example.org/{name}-1.25.tar.bz2",
                    }
                    for name in ["htslib", "samtools", "bcftools"]
                ]
            }
        )
    )
    return manifest


def test_native_manifest_rejects_invalid_hash_before_importing(tmp_path, monkeypatch):
    native = load_script("native_sbom")
    manifest = native_manifest(tmp_path)
    contents = json.loads(manifest.read_text())
    contents["components"][0]["sha256"] = "not-a-source-hash"
    manifest.write_text(json.dumps(contents))
    monkeypatch.setattr(
        native, "_embedded_components", lambda: pytest.fail("invalid source imported")
    )
    with pytest.raises(ValueError, match="invalid source SHA-256"):
        native.collect(manifest)


def test_native_merge_preserves_scanner_inventory_and_independent_versions(tmp_path, monkeypatch):
    native = load_script("native_sbom")
    monkeypatch.setattr(
        native,
        "_embedded_components",
        lambda: [
            native._component("htslib", version, origin, "hts_version()")
            for origin, version in [("wasp2-rust", "1.19.1"), ("pysam", "1.24"), ("cyvcf2", "1.25")]
        ],
    )
    collected = native.collect(native_manifest(tmp_path))
    sources = [
        component for component in collected["components"] if "externalReferences" in component
    ]
    assert len(sources) == 3
    assert all(
        component["externalReferences"][0]["hashes"] == [{"alg": "SHA-256", "content": "a" * 64}]
        for component in sources
    )
    source_path = tmp_path / "native.json"
    source_path.write_text(json.dumps(collected))
    sbom = tmp_path / "sbom.json"
    original = {
        "bomFormat": "CycloneDX",
        "specVersion": "1.6",
        "metadata": {"tools": {"components": [{"name": "syft"}]}},
        "components": [{"type": "library", "name": "libc", "bom-ref": "scanner:libc"}],
        "dependencies": [{"ref": "scanner:libc", "dependsOn": []}],
    }
    sbom.write_text(json.dumps(original))
    native.merge(sbom, source_path)
    first = sbom.read_bytes()
    native.merge(sbom, source_path)
    assert sbom.read_bytes() == first
    result = json.loads(first)
    assert result["components"][0] == original["components"][0]
    assert result["metadata"] == original["metadata"]
    assert result["dependencies"] == original["dependencies"]
    copies = [component for component in result["components"] if component["name"] == "htslib"]
    assert len(copies) == 4
    assert len({component["bom-ref"] for component in copies}) == 4
    assert {component["version"] for component in copies} == {"1.19.1", "1.24", "1.25"}


@pytest.mark.parametrize("invalid", ["bad-json", "bad-hash", "conflicting-reference"])
def test_native_merge_rejects_invalid_input_without_overwriting(tmp_path, invalid):
    native = load_script("native_sbom")
    sbom = tmp_path / "sbom.json"
    original = native._component("htslib", "1.25", "pysam", "hts_version()")
    sbom.write_text(json.dumps({"bomFormat": "CycloneDX", "components": [original]}))
    before = sbom.read_bytes()
    additions = tmp_path / "native.json"
    if invalid == "bad-json":
        additions.write_text("{")
    else:
        component = dict(original)
        if invalid == "bad-hash":
            component["externalReferences"] = [
                {"type": "distribution", "hashes": [{"alg": "SHA-256", "content": "invalid"}]}
            ]
        else:
            component["version"] = "1.24"
        additions.write_text(json.dumps({"components": [component]}))
    with pytest.raises(ValueError):
        native.merge(sbom, additions)
    assert sbom.read_bytes() == before


def test_embedded_htslib_inventory_uses_loaded_versions_and_fails_broken_optional(
    tmp_path, monkeypatch
):
    native = load_script("native_sbom")
    modules = {
        "wasp2_rust": SimpleNamespace(__htslib_version__="1.19.1"),
        "pysam.libchtslib": SimpleNamespace(__file__="pysam-library.so"),
        "pysam.version": SimpleNamespace(
            __htslib_version__="incorrect-metadata",
            __samtools_version__="1.24",
            __bcftools_version__="1.24",
        ),
        "cyvcf2.cyvcf2": SimpleNamespace(__file__="cyvcf2-library.so"),
    }
    monkeypatch.setattr(native.importlib, "import_module", modules.__getitem__)
    monkeypatch.setattr(native.importlib.util, "find_spec", lambda name: object())
    monkeypatch.setattr(
        native,
        "_loaded_htslib_version",
        {"pysam-library.so": "1.24", "cyvcf2-library.so": "1.25"}.__getitem__,
    )
    copies = [
        component for component in native._embedded_components() if component["name"] == "htslib"
    ]
    assert {component["version"] for component in copies} == {"1.19.1", "1.24", "1.25"}
    del modules["cyvcf2.cyvcf2"]
    with pytest.raises(KeyError, match="cyvcf2"):
        native._embedded_components()


def test_loaded_htslib_calls_native_function_with_correct_signature(monkeypatch):
    native = load_script("native_sbom")

    def hts_version():
        assert hts_version.argtypes == []
        assert hts_version.restype is native.ctypes.c_char_p
        return b"1.25"

    monkeypatch.setattr(
        native.ctypes, "CDLL", lambda path: SimpleNamespace(hts_version=hts_version)
    )
    assert native._loaded_htslib_version("library.so") == "1.25"


@pytest.mark.parametrize(
    ("name", "version", "supported"),
    [
        ("htslib", "1.21.2", False),
        ("htslib", "1.21.3", True),
        ("htslib", "1.22.3", False),
        ("htslib", "1.22.4", True),
        ("htslib", "1.23.2", False),
        ("htslib", "1.23.3", True),
        ("htslib", "1.24", False),
        ("htslib", "1.24.1", True),
        ("htslib", "1.25", True),
        ("htslib", "1.19-1-g8f72310", False),
        ("htslib", "1.20.99", False),
        ("htslib", "1.25-rc1", False),
        ("htslib", "unknown", False),
        ("htslib", None, False),
        ("htslib", 1.25, False),
        ("samtools", "1.23.3", False),
        ("samtools", "1.24", False),
        ("samtools", "1.24.1", True),
        ("samtools", "1.25", True),
    ],
)
def test_native_security_baseline_boundaries(tmp_path, name, version, supported):
    native = load_script("native_sbom")
    components = [
        native._component("htslib", "1.25", "source", "manifest"),
        native._component("samtools", "1.25", "source", "manifest"),
    ]
    tested = native._component(name, "placeholder", "embedded", "native")
    tested["version"] = version
    components.append(tested)
    inventory = tmp_path / "native.json"
    inventory.write_text(json.dumps({"components": components}))
    if supported:
        native.check(inventory)
    else:
        with pytest.raises(ValueError, match="Unsupported native security baseline") as error:
            native.check(inventory)
        assert tested["bom-ref"] in str(error.value)
        assert str(version) in str(error.value)


def test_native_security_rejects_unsafe_embedded_copy_beside_current_cli(tmp_path):
    native = load_script("native_sbom")
    inventory = tmp_path / "native.json"
    components = [
        native._component("htslib", "1.25", "source", "manifest"),
        native._component("samtools", "1.25", "source", "manifest"),
        native._component("htslib", "1.25", "wasp2-rust", "hts_version()"),
        native._component("htslib", "1.24", "pysam", "hts_version()"),
        native._component("htslib", "1.19-1-g8f72310", "cyvcf2", "hts_version()"),
    ]
    inventory.write_text(json.dumps({"components": components}))
    with pytest.raises(ValueError) as error:
        native.check(inventory)
    assert "wasp2:native:pysam:htslib@1.24: 1.24" in str(error.value)
    assert "wasp2:native:cyvcf2:htslib@1.19-1-g8f72310: 1.19-1-g8f72310" in str(error.value)


@pytest.mark.parametrize("missing", ["htslib", "samtools"])
def test_native_security_requires_both_native_projects(tmp_path, missing):
    native = load_script("native_sbom")
    inventory = tmp_path / "native.json"
    inventory.write_text(
        json.dumps(
            {
                "components": [
                    native._component(name, "1.25", "source", "manifest")
                    for name in ["htslib", "samtools"]
                    if name != missing
                ]
            }
        )
    )
    with pytest.raises(ValueError, match="missing required HTSlib or Samtools"):
        native.check(inventory)
