#!/usr/bin/env python3
"""Require successful stable-branch validation for the exact tagged commit."""

import json
import os
import re
from urllib.parse import urlencode
from urllib.request import Request, urlopen

WORKFLOWS = ("ci.yml", "build.yml", "docs.yml", "security.yml", "ecosystem.yml", "codeql.yml")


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
    if re.fullmatch(r"[\w.-]+/[\w.-]+", repository) is None:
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
    main()
