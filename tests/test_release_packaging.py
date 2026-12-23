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
        lambda name: SimpleNamespace(
            __file__="native.so",
            __version__="1.5.0",
            research_linear_enabled=lambda: True,
        ),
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
        "publish-docs",
        "verify-public-release",
    ]:
        assert re.search(r"needs: \[publication-gate,", jobs[job])
    assert "publish-docs" in jobs["verify-public-release"]
    assert "upgrade-test" in gate
    assert "attestations: write" not in jobs["package"]
    assert "actions/attest@" not in jobs["package"]
    assert "attest-packages" in jobs["publish-pypi"]


def test_release_pull_requests_cannot_skip_metadata_or_test_only_changes():
    workflow = (ROOT / ".github/workflows/release.yml").read_text()
    trigger = workflow.split("  pull_request:\n", 1)[1].split("\nconcurrency:", 1)[0]
    assert "branches: [master]" in trigger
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
    deploy = docs.split("\n  deploy:\n", 1)[1]
    assert "inputs.deploy" in deploy
    assert "github.event_name == 'push'" not in deploy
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


@pytest.mark.parametrize("capability", ["missing", "disabled"])
def test_public_installation_rejects_missing_or_disabled_research_linear(monkeypatch, capability):
    checker = load_script("public_install_check")
    monkeypatch.setenv("EXPECTED_WASP2_VERSION", "1.5.0")
    monkeypatch.setattr(checker.importlib.metadata, "version", lambda name: "1.5.0")
    if capability == "missing":
        ext = SimpleNamespace(__file__="native.so", __version__="1.5.0")
    else:
        ext = SimpleNamespace(
            __file__="native.so",
            __version__="1.5.0",
            research_linear_enabled=lambda: False,
        )
    monkeypatch.setattr(checker.importlib, "import_module", lambda name: ext)
    monkeypatch.setattr(checker.subprocess, "check_output", lambda *a, **k: "WASP2 1.5.0")
    monkeypatch.setattr(checker.subprocess, "run", lambda *a, **k: None)
    monkeypatch.setattr(
        checker, "verify_analysis", lambda *a, **k: pytest.fail("Should fail before analysis")
    )
    with pytest.raises(ValueError, match="research.linear"):
        checker.main()


@pytest.mark.parametrize("with_e2e", [False, True])
def test_public_installation_e2e_flag_is_opt_in(monkeypatch, with_e2e):
    checker = load_script("public_install_check")
    monkeypatch.setenv("EXPECTED_WASP2_VERSION", "1.5.0")
    monkeypatch.setattr(checker.importlib.metadata, "version", lambda name: "1.5.0")
    monkeypatch.setattr(
        checker.importlib,
        "import_module",
        lambda name: SimpleNamespace(
            __file__="native.so",
            __version__="1.5.0",
            research_linear_enabled=lambda: True,
        ),
    )
    monkeypatch.setattr(checker.subprocess, "check_output", lambda *a, **k: "WASP2 1.5.0")
    monkeypatch.setattr(checker.subprocess, "run", lambda *a, **k: None)
    called = []
    monkeypatch.setattr(checker, "verify_analysis", lambda exe: called.append("analysis"))
    monkeypatch.setattr(checker, "verify_e2e", lambda bin_dir: called.append("e2e"))
    checker.main(["--e2e"] if with_e2e else [])
    assert called == (["analysis", "e2e"] if with_e2e else ["analysis"])


def test_public_installation_e2e_requires_bwa_and_samtools(monkeypatch, tmp_path):
    checker = load_script("public_install_check")
    monkeypatch.setattr(
        checker.shutil, "which", lambda tool: None if tool == "bwa" else "/usr/bin/" + tool
    )
    with pytest.raises(RuntimeError, match="bwa"):
        checker.verify_e2e(tmp_path)


def test_maintenance_failure_preserves_multi_cadence_and_clears_recovered_jobs():
    reporter = load_script("maintenance_failure")
    calls = []
    existing_state = json.dumps(
        {
            "external-links": "https://example.test/run/monday",
            "core": "https://example.test/run/tuesday",
        }
    )
    existing_body = (
        f"{reporter.MARKER}\n"
        f"{reporter.STATE_PREFIX} {existing_state} -->\n\n"
        "Failed checks: core, external-links\n\n"
        "Latest run: https://example.test/run/tuesday\n"
    )

    def request(method, path, data=None):
        calls.append((method, path, data))
        if method == "GET":
            return [
                {
                    "number": 42,
                    "title": reporter.TITLE,
                    "body": existing_body,
                    "labels": [{"name": "bug"}],
                    "user": {"login": "github-actions[bot]"},
                }
            ]
        return {"number": 42}

    results = {
        "core": {"result": "success"},
        "channel-version-sync": {"result": "failure"},
        "external-links": {"result": "skipped"},
    }
    assert (
        reporter.report(results, request, "https://example.test/run/wednesday", label="maintenance")
        == 42
    )
    assert [call[0] for call in calls] == ["GET", "PATCH"]
    patch_payload = calls[1][2]
    assert patch_payload["labels"] == ["bug", "maintenance"]
    patched_body = patch_payload["body"]
    assert "external-links" in patched_body
    assert "https://example.test/run/monday" in patched_body
    assert "channel-version-sync" in patched_body
    assert "https://example.test/run/wednesday" in patched_body
    assert "core" not in patched_body


def test_maintenance_failure_migrates_legacy_issue_body_without_losing_jobs():
    reporter = load_script("maintenance_failure")
    calls = []
    legacy_body = (
        f"{reporter.MARKER}\n\n"
        "Failed checks: external-links\n\n"
        "Latest run: https://example.test/run/old\n"
    )

    def request(method, path, data=None):
        calls.append((method, path, data))
        if method == "GET":
            return [
                {
                    "number": 11,
                    "title": reporter.TITLE,
                    "body": legacy_body,
                    "user": {"login": "github-actions[bot]"},
                }
            ]
        return {"number": 11}

    reporter.report(
        {"core": {"result": "failure"}, "external-links": {"result": "skipped"}},
        request,
        "https://example.test/run/new",
    )
    body = calls[1][2]["body"]
    assert "external-links" in body
    assert "core" in body
    assert "https://example.test/run/old" in body
    assert "https://example.test/run/new" in body


class _MockResponse:
    def __init__(self, body: bytes = b"", headers: dict[str, str] | None = None, status: int = 200):
        self._buf = io.BytesIO(body)
        self.headers = headers or {}
        self.status = status

    def read(self, *args, **kwargs):
        return self._buf.read(*args, **kwargs)

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def test_channel_sync_passes_when_all_channels_agree(monkeypatch):
    sync = load_script("check_release_channel_sync")
    digest = "sha256:" + "a" * 64

    def fake_urlopen(req, timeout=30):
        url = req.full_url
        if "api.github.com/repos/mcvickerlab/WASP2/releases/latest" in url:
            return _MockResponse(
                json.dumps(
                    {
                        "tag_name": "v1.5.0",
                        "draft": False,
                        "prerelease": False,
                        "published_at": "2026-12-20T00:00:00Z",
                    }
                ).encode()
            )
        if "pypi.org/pypi/wasp2/json" in url:
            return _MockResponse(
                json.dumps(
                    {
                        "info": {"version": "1.5.0"},
                        "releases": {"1.5.0": [{"filename": "wasp2-1.5.0.whl", "yanked": False}]},
                    }
                ).encode()
            )
        if "ghcr.io/token" in url:
            return _MockResponse(json.dumps({"token": "tok"}).encode())
        if "ghcr.io/v2/mcvickerlab/wasp2/manifests/" in url:
            return _MockResponse(headers={"Docker-Content-Digest": digest})
        if "mcvickerlab.github.io/WASP2/" in url:
            return _MockResponse(b"<html><body>WASP2 v1.5.0 documentation</body></html>")
        if "api.anaconda.org/package/bioconda/wasp2" in url:
            return _MockResponse(
                json.dumps({"latest_version": "1.5.0", "versions": ["1.4.1", "1.5.0"]}).encode()
            )
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(sync, "urlopen", fake_urlopen)
    report = sync.verify_all(expected_version="1.5.0")
    assert report["status"] == "ok"
    assert report["channels"]["ghcr"]["digest"] == digest
    assert report["channels"]["bioconda"]["status"] == "ok"


def test_channel_sync_bioconda_grace_window_and_skip(monkeypatch):
    sync = load_script("check_release_channel_sync")
    from datetime import datetime, timezone

    digest = "sha256:" + "b" * 64
    bioconda_calls = []

    def fake_urlopen(req, timeout=30):
        url = req.full_url
        if "api.github.com/repos/" in url:
            return _MockResponse(
                json.dumps(
                    {
                        "tag_name": "v1.5.0",
                        "draft": False,
                        "prerelease": False,
                        "published_at": "2026-12-20T00:00:00Z",
                    }
                ).encode()
            )
        if "pypi.org/pypi/" in url:
            return _MockResponse(
                json.dumps(
                    {
                        "info": {"version": "1.5.0"},
                        "releases": {"1.5.0": [{"filename": "wasp2-1.5.0.whl", "yanked": False}]},
                    }
                ).encode()
            )
        if "ghcr.io/token" in url:
            return _MockResponse(json.dumps({"token": "tok"}).encode())
        if "ghcr.io/v2/" in url:
            return _MockResponse(headers={"Docker-Content-Digest": digest})
        if "mcvickerlab.github.io/WASP2/" in url:
            return _MockResponse(b"WASP2 v1.5.0 documentation")
        if "api.anaconda.org/package/bioconda/wasp2" in url:
            bioconda_calls.append(url)
            return _MockResponse(
                json.dumps({"latest_version": "1.4.1", "versions": ["1.4.1"]}).encode()
            )
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(sync, "urlopen", fake_urlopen)
    # Within 7-day grace window (3 days after publish) -> passes with grace_window status
    within = sync.verify_all(
        expected_version="1.5.0",
        now=datetime(2026, 12, 23, 0, 0, tzinfo=timezone.utc),
    )
    assert within["channels"]["bioconda"]["status"] == "grace_window"

    # Past 7-day grace window (8 days after publish) -> fails
    with pytest.raises(ValueError, match="grace window has expired"):
        sync.verify_all(
            expected_version="1.5.0",
            now=datetime(2026, 12, 28, 0, 0, tzinfo=timezone.utc),
        )

    # With skip_bioconda=True -> skips Bioconda completely
    bioconda_calls.clear()
    skipped = sync.verify_all(
        expected_version="1.5.0",
        skip_bioconda=True,
        now=datetime(2026, 12, 28, 0, 0, tzinfo=timezone.utc),
    )
    assert "bioconda" not in skipped["channels"]
    assert bioconda_calls == []


@pytest.mark.parametrize("fault", ["ghcr_mismatch", "pypi_old", "pypi_yanked", "docs_stale"])
def test_channel_sync_detects_channel_drift(monkeypatch, fault):
    sync = load_script("check_release_channel_sync")
    digest_v = "sha256:" + "a" * 64
    digest_latest = "sha256:" + ("c" if fault == "ghcr_mismatch" else "a") * 64

    def fake_urlopen(req, timeout=30):
        url = req.full_url
        if "api.github.com/repos/" in url:
            return _MockResponse(
                json.dumps(
                    {
                        "tag_name": "v1.5.0",
                        "draft": False,
                        "prerelease": False,
                        "published_at": "2026-12-20T00:00:00Z",
                    }
                ).encode()
            )
        if "pypi.org/pypi/" in url:
            ver = "1.4.1" if fault == "pypi_old" else "1.5.0"
            files = [{"filename": "wasp2.whl", "yanked": fault == "pypi_yanked"}]
            return _MockResponse(
                json.dumps({"info": {"version": ver}, "releases": {"1.5.0": files}}).encode()
            )
        if "ghcr.io/token" in url:
            return _MockResponse(json.dumps({"token": "tok"}).encode())
        if url.endswith("/manifests/1.5.0"):
            return _MockResponse(headers={"Docker-Content-Digest": digest_v})
        if url.endswith("/manifests/latest"):
            return _MockResponse(headers={"Docker-Content-Digest": digest_latest})
        if "mcvickerlab.github.io/WASP2/" in url:
            banner = (
                b"WASP2 v1.4.1 documentation"
                if fault == "docs_stale"
                else b"WASP2 v1.5.0 documentation"
            )
            return _MockResponse(banner)
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(sync, "urlopen", fake_urlopen)
    with pytest.raises(ValueError, match="Release channel synchronization failed"):
        sync.verify_all(expected_version="1.5.0", skip_bioconda=True)


def test_workflow_heartbeat_checks_all_five_workflows_and_pings_on_success(monkeypatch):
    hb = load_script("workflow_heartbeat")
    from datetime import datetime, timezone

    now = datetime(2026, 12, 22, 12, 0, tzinfo=timezone.utc)
    seen_workflows = []
    pings = []

    def fake_urlopen(req, timeout=30):
        url = req.full_url
        if url.startswith("https://hc-ping.example/"):
            pings.append(url)
            return _MockResponse(b"OK", status=200)
        for workflow, _age, _req_ok in hb.SCHEDULED_WORKFLOWS:
            if f"/workflows/{workflow}/runs" in url:
                seen_workflows.append(workflow)
                run = {
                    "id": 100 + len(seen_workflows),
                    "event": "schedule",
                    "created_at": "2026-12-21T05:23:00Z",
                    "status": "in_progress" if workflow == "maintenance.yml" else "completed",
                    "conclusion": None if workflow == "maintenance.yml" else "success",
                }
                return _MockResponse(json.dumps({"workflow_runs": [run]}).encode())
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(hb, "urlopen", fake_urlopen)
    report = hb.check_all(
        "mcvickerlab/WASP2",
        "token",
        ping_url="https://hc-ping.example/secret-id",
        now=now,
    )
    assert report["status"] == "ok"
    assert set(seen_workflows) == {
        "maintenance.yml",
        "acceptance-report.yml",
        "ci-extended.yml",
        "codeql.yml",
        "security.yml",
    }
    assert pings == ["https://hc-ping.example/secret-id"]
    assert report["ping_host"] == "hc-ping.example"

    with pytest.raises(ValueError, match="https://"):
        hb.send_heartbeat_ping("http://insecure.example/ping")


@pytest.mark.parametrize(
    "scenario",
    ["stale_codeql", "failed_ci_extended", "failed_acceptance", "missing_runs"],
)
def test_workflow_heartbeat_fails_without_ping_on_unhealthy_schedule(monkeypatch, scenario):
    hb = load_script("workflow_heartbeat")
    from datetime import datetime, timezone

    now = datetime(2026, 12, 22, 12, 0, tzinfo=timezone.utc)
    pings = []

    def fake_urlopen(req, timeout=30):
        url = req.full_url
        if url.startswith("https://hc-ping.example/"):
            pings.append(url)
            return _MockResponse(b"OK", status=200)
        for workflow, _age, _req_ok in hb.SCHEDULED_WORKFLOWS:
            if f"/workflows/{workflow}/runs" in url:
                if scenario == "missing_runs" and workflow == "security.yml":
                    return _MockResponse(json.dumps({"workflow_runs": []}).encode())
                created = (
                    "2026-12-01T06:00:00Z"
                    if scenario == "stale_codeql" and workflow == "codeql.yml"
                    else "2026-12-21T05:23:00Z"
                )
                conclusion = "success"
                if scenario == "failed_ci_extended" and workflow == "ci-extended.yml":
                    conclusion = "failure"
                if scenario == "failed_acceptance" and workflow == "acceptance-report.yml":
                    conclusion = "failure"
                run = {
                    "id": 99,
                    "event": "schedule",
                    "created_at": created,
                    "status": "completed",
                    "conclusion": conclusion,
                }
                return _MockResponse(json.dumps({"workflow_runs": [run]}).encode())
        raise AssertionError(f"Unexpected URL: {url}")

    monkeypatch.setattr(hb, "urlopen", fake_urlopen)
    with pytest.raises(ValueError, match="Scheduled workflow heartbeat failed"):
        hb.check_all(
            "mcvickerlab/WASP2",
            "token",
            ping_url="https://hc-ping.example/secret-id",
            now=now,
        )
    assert pings == []


def test_maintenance_schedule_guards_day1_qualification_and_new_jobs():
    maintenance = (ROOT / ".github/workflows/maintenance.yml").read_text()
    jobs = dict(re.findall(r"(?ms)^  ([a-z0-9-]+):\n(.*?)(?=^  [a-z0-9-]+:\n|\Z)", maintenance))
    for daily_job in [
        "core",
        "package",
        "docs",
        "security",
        "codeql",
        "ecosystem",
        "containers",
    ]:
        assert "github.event.schedule == '17 3 * * *'" in jobs[daily_job], daily_job
    # Day-1 safe qualification distinguishes unsupported vs unavailable
    qual = jobs["stable-qualification"]
    assert "unsupported)" in qual and "unavailable)" in qual
    assert "needs.resolve.outputs.stable_version != ''" in qual
    # New jobs exist, declare minimal job-level permissions, and feed report-failure
    for new_job in [
        "external-links",
        "channel-version-sync",
        "public-e2e-weekly",
        "workflow-heartbeat",
    ]:
        assert new_job in jobs, new_job
        assert "permissions:\n" in jobs[new_job], f"{new_job} missing explicit permissions"
        assert new_job in jobs["report-failure"], f"{new_job} missing from report-failure.needs"
    # .lychee.toml allowlist covers required noisy/placeholder URLs
    lychee = (ROOT / ".lychee.toml").read_text()
    for pattern in ["fonts\\.googleapis", "fonts\\.gstatic", "nmeth\\.3582", "XXXXXXX", "\\.git"]:
        assert pattern in lychee, pattern


def test_maintenance_and_release_external_actions_are_sha_pinned_with_version_comments():
    for name in ("maintenance.yml", "release.yml"):
        text = (ROOT / ".github/workflows" / name).read_text()
        for lineno, line in enumerate(text.splitlines(), 1):
            match = re.match(r"^\s*-?\s*uses:\s*([^\s#]+)(.*)$", line)
            if not match:
                continue
            target, rest = match.group(1), match.group(2)
            if target.startswith("./"):
                continue
            assert re.fullmatch(r"[^@]+@[0-9a-f]{40}", target), (
                f"{name}:{lineno} unpinned: {target}"
            )
            assert re.search(r"#\s*(v\d+|stable)", rest), (
                f"{name}:{lineno} missing version comment: {line}"
            )


def test_container_smoke_test_checks_research_linear_and_count_cohort():
    script = (ROOT / "scripts/container_smoke_test.sh").read_text()
    assert "research_linear_enabled()" in script
    assert "wasp2-count count-cohort" in script


def test_public_install_check_resolves_wolfi_symlinked_python_scripts(tmp_path, monkeypatch):
    """Wolfi symlinks /usr/local/bin/python -> /usr/bin/python3.13 while scripts live in /usr/bin."""
    checker = load_script("public_install_check")
    usr_bin = tmp_path / "usr" / "bin"
    local_bin = tmp_path / "usr" / "local" / "bin"
    usr_bin.mkdir(parents=True)
    local_bin.mkdir(parents=True)

    real_py = usr_bin / "python3.13"
    real_py.write_text("#!/bin/sh\n")
    symlink_py = local_bin / "python"
    symlink_py.symlink_to(real_py)
    for cmd in checker.CLI_COMMANDS:
        (usr_bin / cmd).write_text("#!/bin/sh\n")

    # Simulate system/Wolfi Python (not a virtualenv: sys.prefix == sys.base_prefix)
    monkeypatch.setattr(checker.sys, "prefix", "/usr")
    monkeypatch.setattr(checker.sys, "base_prefix", "/usr")

    # Even if sysconfig points elsewhere, resolved symlink parent (/usr/bin) locates all 3 scripts
    monkeypatch.setattr(checker.sysconfig, "get_path", lambda name: str(tmp_path / "other"))
    assert checker.resolve_scripts_dir(symlink_py) == usr_bin.resolve()

    # When sysconfig.get_path("scripts") points to /usr/bin, it also resolves cleanly
    monkeypatch.setattr(checker.sysconfig, "get_path", lambda name: str(usr_bin))
    assert checker.resolve_scripts_dir(symlink_py) == usr_bin


def test_public_install_check_prefers_venv_bin_and_fails_closed(tmp_path, monkeypatch):
    checker = load_script("public_install_check")
    venv_bin = tmp_path / "venv" / "bin"
    sys_bin = tmp_path / "sys" / "bin"
    venv_bin.mkdir(parents=True)
    sys_bin.mkdir(parents=True)

    sys_py = sys_bin / "python3.13"
    sys_py.write_text("#!/bin/sh\n")
    venv_py = venv_bin / "python"
    venv_py.symlink_to(sys_py)
    for cmd in checker.CLI_COMMANDS:
        (venv_bin / cmd).write_text("#!/bin/sh\n")
        (sys_bin / cmd).write_text("#!/bin/sh\n")

    monkeypatch.setattr(checker.sys, "prefix", str(tmp_path / "venv"))
    monkeypatch.setattr(checker.sys, "base_prefix", str(tmp_path / "sys"))
    monkeypatch.setattr(checker.sysconfig, "get_path", lambda name: str(venv_bin))
    # Active virtualenv takes precedence over base/system scripts dir
    assert checker.resolve_scripts_dir(venv_py) == venv_bin

    # A broken virtualenv must NOT leak to base_prefix scripts via symlink resolution
    broken_venv_bin = tmp_path / "broken_venv" / "bin"
    broken_venv_bin.mkdir(parents=True)
    broken_py = broken_venv_bin / "python"
    broken_py.symlink_to(sys_py)
    monkeypatch.setattr(checker.sys, "prefix", str(tmp_path / "broken_venv"))
    monkeypatch.setattr(checker.sysconfig, "get_path", lambda name: str(broken_venv_bin))
    assert checker.resolve_scripts_dir(broken_py) == broken_venv_bin
