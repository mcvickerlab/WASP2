#!/usr/bin/env python3
"""Resolve development and, when available, published stable maintenance targets."""

import json
import os
import re
import subprocess
import sys
from urllib.error import HTTPError
from urllib.request import Request, urlopen


def git(*args: str) -> str:
    return subprocess.check_output(["git", *args], text=True).strip()


def resolve(repository: str, token: str) -> tuple[dict, str]:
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
        return targets, ""
    tag = release["tag_name"]
    if release["draft"] or release["prerelease"] or re.fullmatch(r"v\d+\.\d+\.\d+", tag) is None:
        raise ValueError("Expected a published stable semantic-version release")
    stable = git("rev-parse", "refs/tags/" + tag + "^{commit}")
    subprocess.run(["git", "merge-base", "--is-ancestor", stable, "origin/master"], check=True)
    targets["include"].append({"name": "stable", "sha": stable, "ref": "refs/tags/" + tag})
    return targets, tag[1:]


def main() -> None:
    targets, version = resolve(os.environ["GITHUB_REPOSITORY"], os.environ["GH_TOKEN"])
    with open(os.environ["GITHUB_OUTPUT"], "a") as output:
        output.write("targets=" + json.dumps(targets) + "\n")
        output.write("stable_version=" + version + "\n")
    print(json.dumps(targets, indent=2))


if __name__ == "__main__":
    main()
