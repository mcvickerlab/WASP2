#!/usr/bin/env python3
"""Deduplicate explicitly enabled scheduled-maintenance failure reports."""

import json
import os
import re
from urllib.request import Request, urlopen

TITLE = "Scheduled maintenance needs attention"
MARKER = "<!-- wasp2-maintenance-failure -->"


def report(results: dict, request, run_url: str) -> int:
    failed = [name for name, job in results.items() if job.get("result") == "failure"]
    if not failed:
        raise ValueError("No failed maintenance jobs to report")
    body = MARKER + "\n\nFailed checks: " + ", ".join(failed) + f"\n\nLatest run: {run_url}\n"
    page = 1
    while True:
        issues = request("GET", f"/issues?state=open&per_page=100&page={page}")
        for issue in issues:
            if (
                "pull_request" not in issue
                and issue.get("user", {}).get("login") == "github-actions[bot]"
                and issue.get("title") == TITLE
                and MARKER in (issue.get("body") or "")
            ):
                number = issue["number"]
                request("PATCH", f"/issues/{number}", {"body": body})
                return number
        if len(issues) < 100:
            break
        page += 1
    issue = request("POST", "/issues", {"title": TITLE, "body": body})
    return issue["number"]


def main() -> None:
    if os.environ.get("WASP2_MAINTENANCE_ISSUES_ENABLED") != "true":
        print("Maintenance issue reporting is disabled.")
        return
    repository = os.environ["GITHUB_REPOSITORY"]
    if re.fullmatch(r"[\w.-]+/[\w.-]+", repository) is None:
        raise ValueError("Invalid GitHub repository")

    def request(method: str, path: str, data=None):
        payload = json.dumps(data).encode() if data is not None else None
        req = Request(
            f"https://api.github.com/repos/{repository}{path}",
            data=payload,
            method=method,
            headers={
                "Authorization": "Bearer " + os.environ["GH_TOKEN"],
                "Accept": "application/vnd.github+json",
                "Content-Type": "application/json",
            },
        )
        with urlopen(req, timeout=30) as response:
            return json.load(response)

    run_url = f"https://github.com/{repository}/actions/runs/{os.environ['GITHUB_RUN_ID']}"
    number = report(json.loads(os.environ["MAINTENANCE_RESULTS"]), request, run_url)
    print(f"Maintenance issue: #{number}")


if __name__ == "__main__":
    main()
