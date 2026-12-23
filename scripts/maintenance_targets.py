#!/usr/bin/env python3
"""Resolve development and, when available, published stable maintenance targets."""

import ast
import json
import os
import re
import subprocess
import sys
from urllib.error import HTTPError
from urllib.request import Request, urlopen

# Increment when reusable workflows require a different source layout or interface.
MAINTENANCE_CONTRACT = 1


def qualifies_for_source_checks(commit: str) -> bool:
    try:
        source = git("show", commit + ":scripts/maintenance_targets.py")
    except subprocess.CalledProcessError:
        return False
    try:
        statements = ast.parse(source).body
    except SyntaxError:
        return False
    for statement in statements:
        if isinstance(statement, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == "MAINTENANCE_CONTRACT"
            for target in statement.targets
        ):
            try:
                value = ast.literal_eval(statement.value)
            except (ValueError, TypeError):
                return False
            return type(value) is int and value == MAINTENANCE_CONTRACT
    return False


def git(*args: str) -> str:
    return subprocess.check_output(["git", *args], text=True).strip()


def resolve(repository: str, token: str) -> tuple[dict, str, str]:
    if re.fullmatch(r"[\w.-]+/[\w.-]+", repository) is None:
        raise ValueError("Invalid GitHub repository")
    targets = {
        "include": [
            {"name": "development", "sha": git("rev-parse", "origin/dev"), "ref": "refs/heads/dev"}
        ]
    }
    request = Request(
        f"https://api.github.com/repos/{repository}/releases/latest",
        headers={"Authorization": "Bearer " + token},
    )
    try:
        with urlopen(request, timeout=30) as response:
            release = json.load(response)
    except HTTPError as error:
        if error.code != 404:
            raise
        print(
            "No published stable release; validating development only. Tags and legacy images are not approval evidence.",
            file=sys.stderr,
        )
        return targets, "", "unavailable"
    tag = release["tag_name"]
    if release["draft"] or release["prerelease"] or re.fullmatch(r"v\d+\.\d+\.\d+", tag) is None:
        raise ValueError("Expected a published stable semantic-version release")
    stable = git("rev-parse", "refs/tags/" + tag + "^{commit}")
    subprocess.run(["git", "merge-base", "--is-ancestor", stable, "origin/master"], check=True)
    qualified = qualifies_for_source_checks(stable)
    if qualified:
        targets["include"].append({"name": "stable", "sha": stable, "ref": "refs/tags/" + tag})
    else:
        print(
            f"{tag} lacks source maintenance contract {MAINTENANCE_CONTRACT}; stable source qualification is unsupported.",
            file=sys.stderr,
        )
    return targets, tag[1:], "supported" if qualified else "unsupported"


def main() -> None:
    targets, version, qualification = resolve(
        os.environ["GITHUB_REPOSITORY"], os.environ["GH_TOKEN"]
    )
    with open(os.environ["GITHUB_OUTPUT"], "a") as output:
        output.write("targets=" + json.dumps(targets) + "\n")
        output.write("stable_version=" + version + "\n")
        output.write("stable_qualification=" + qualification + "\n")
    print(json.dumps(targets, indent=2))


if __name__ == "__main__":
    main()
