#!/usr/bin/env python3
"""Verify exact-commit release checks and tested package provenance."""

import argparse
import hashlib
import json
import os
import re
import subprocess
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

WORKFLOWS = ("ci.yml", "build.yml", "docs.yml", "security.yml", "ecosystem.yml", "codeql.yml")


def verify_packages(packages: Path, checksums: Path, sha: str, repository: str, ref: str) -> None:
    """Verify the complete tested bundle and its existing signed provenance."""
    if re.fullmatch(r"[0-9a-f]{40}", sha) is None:
        raise ValueError("Expected an immutable commit SHA")
    if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9-]*/[A-Za-z0-9_.-]+", repository) is None:
        raise ValueError("Invalid GitHub repository")
    if not ref.startswith("refs/tags/v"):
        raise ValueError("Package publication requires a version tag")
    expected = {}
    for line in checksums.read_text().splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  ([A-Za-z0-9_.+-]+(?:\.whl|\.tar\.gz))", line)
        if match is None or match[2] in expected:
            raise ValueError("Invalid or duplicate package checksum entry")
        expected[match[2]] = match[1]
    artifacts = sorted(packages.iterdir())
    if not expected or {path.name for path in artifacts} != set(expected):
        raise ValueError("Package bundle does not match the tested checksum manifest")
    # Check the entire local bundle before contacting GitHub or staging uploads.
    for artifact in artifacts:
        if artifact.is_symlink() or not artifact.is_file():
            raise ValueError(f"Package is not a regular file: {artifact.name}")
        if hashlib.sha256(artifact.read_bytes()).hexdigest() != expected[artifact.name]:
            raise ValueError(f"Tested package checksum differs: {artifact.name}")
    for artifact in artifacts:
        subprocess.run(
            [
                "gh",
                "attestation",
                "verify",
                str(artifact),
                "--repo",
                repository,
                "--signer-workflow",
                f"{repository}/.github/workflows/release.yml",
                "--source-digest",
                sha,
                "--source-ref",
                ref,
                "--deny-self-hosted-runners",
            ],
            check=True,
        )


def verify_run(runs: list[dict], sha: str, workflow: str) -> dict:
    eligible = [
        run
        for run in runs
        if run.get("head_sha") == sha
        and run.get("event") == "push"
        and run.get("head_branch") == "master"
        and run.get("path") == f".github/workflows/{workflow}"
    ]
    if not eligible:
        raise ValueError(f"Missing exact-commit master push validation: {workflow}")
    latest = max(eligible, key=lambda run: (run["id"], run.get("run_attempt", 1)))
    if latest.get("status") != "completed" or latest.get("conclusion") != "success":
        raise ValueError(f"Validation is incomplete or unsuccessful: {workflow}")
    return latest


def main() -> None:
    sha = os.environ["GITHUB_SHA"]
    repository = os.environ["GITHUB_REPOSITORY"]
    if re.fullmatch(r"[0-9a-f]{40}", sha) is None:
        raise ValueError("Expected an immutable commit SHA")
    if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9-]*/[A-Za-z0-9_.-]+", repository) is None:
        raise ValueError("Invalid GitHub repository")
    if os.environ.get("WASP2_RELEASE_ENABLED") != "true":
        raise ValueError("Publication is disabled")
    if not os.environ.get("GITHUB_REF", "").startswith("refs/tags/v"):
        raise ValueError("Publication requires a version tag")
    for workflow in WORKFLOWS:
        query = urlencode({"head_sha": sha, "event": "push", "branch": "master", "per_page": 100})
        url = f"https://api.github.com/repos/{repository}/actions/workflows/{workflow}/runs?{query}"
        request = Request(
            url,
            headers={
                "Authorization": "Bearer " + os.environ["GH_TOKEN"],
                "Accept": "application/vnd.github+json",
                "X-GitHub-Api-Version": "2022-11-28",
            },
        )
        with urlopen(request, timeout=30) as response:
            document = json.load(response)
        run = verify_run(document["workflow_runs"], sha, workflow)
        print(f"Validated {workflow}: {run['html_url']}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packages", type=Path)
    parser.add_argument("--checksums", type=Path)
    args = parser.parse_args()
    if (args.packages is None) != (args.checksums is None):
        parser.error("--packages and --checksums must be supplied together")
    if args.packages is not None:
        verify_packages(
            args.packages,
            args.checksums,
            os.environ["GITHUB_SHA"],
            os.environ["GITHUB_REPOSITORY"],
            os.environ["GITHUB_REF"],
        )
    else:
        main()
