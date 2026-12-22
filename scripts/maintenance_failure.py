#!/usr/bin/env python3
"""Deduplicate explicitly enabled scheduled-maintenance failure reports."""

import json
import os
import re
from urllib.request import Request, urlopen

TITLE = "Scheduled maintenance needs attention"
MARKER = "<!-- wasp2-maintenance-failure -->"
STATE_PREFIX = "<!-- wasp2-maintenance-state:"
STATE_RE = re.compile(r"<!-- wasp2-maintenance-state:\s*(\{.*?\})\s*-->", re.DOTALL)
LEGACY_FAILED_RE = re.compile(r"^Failed checks:\s*(.+)$", re.MULTILINE)
LEGACY_RUN_RE = re.compile(r"^Latest run:\s*(\S+)$", re.MULTILINE)


def _parse_existing_failures(body: str) -> dict[str, str]:
    """Extract previously recorded active failures from a maintenance issue body."""
    state_match = STATE_RE.search(body)
    if state_match is not None:
        try:
            parsed = json.loads(state_match.group(1))
        except json.JSONDecodeError:
            parsed = None
        if isinstance(parsed, dict):
            return {str(name): str(url) for name, url in parsed.items() if str(name).strip()}

    legacy_match = LEGACY_FAILED_RE.search(body)
    if legacy_match is None:
        return {}
    run_match = LEGACY_RUN_RE.search(body)
    fallback_url = run_match.group(1).strip() if run_match else ""
    return {name.strip(): fallback_url for name in legacy_match.group(1).split(",") if name.strip()}


def _merge_failures(existing: dict[str, str], results: dict, run_url: str) -> dict[str, str]:
    """Merge current cadence results into active failures without dropping skipped cadences."""
    merged = dict(existing)
    for name, job in results.items():
        outcome = job.get("result")
        if outcome == "failure":
            merged[name] = run_url
        elif outcome == "success":
            merged.pop(name, None)
    return dict(sorted(merged.items()))


def _render_body(active: dict[str, str], run_url: str) -> str:
    state_comment = f"{STATE_PREFIX} {json.dumps(active, sort_keys=True)} -->"
    failed_list = ", ".join(active)
    details = "\n".join(
        f"- `{name}`: {url}" if url else f"- `{name}`" for name, url in active.items()
    )
    return (
        f"{MARKER}\n{state_comment}\n\n"
        f"Failed checks: {failed_list}\n\n"
        f"{details}\n\n"
        f"Latest run: {run_url}\n"
    )


def report(
    results: dict,
    request,
    run_url: str,
    *,
    label: str | None = None,
) -> int:
    failed = [name for name, job in results.items() if job.get("result") == "failure"]
    if not failed:
        raise ValueError("No failed maintenance jobs to report")
    cleaned_label = (label or "").strip() or None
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
                existing = _parse_existing_failures(issue.get("body") or "")
                merged = _merge_failures(existing, results, run_url)
                payload: dict[str, object] = {"body": _render_body(merged, run_url)}
                if cleaned_label:
                    existing_labels = [
                        str(item["name"])
                        for item in issue.get("labels", [])
                        if isinstance(item, dict) and item.get("name")
                    ]
                    if cleaned_label not in existing_labels:
                        payload["labels"] = sorted({*existing_labels, cleaned_label})
                request("PATCH", f"/issues/{number}", payload)
                return number
        if len(issues) < 100:
            break
        page += 1
    active = _merge_failures({}, results, run_url)
    payload = {"title": TITLE, "body": _render_body(active, run_url)}
    if cleaned_label:
        payload["labels"] = [cleaned_label]
    issue = request("POST", "/issues", payload)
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
    label = os.environ.get("WASP2_MAINTENANCE_ISSUE_LABEL", "maintenance").strip() or None
    number = report(json.loads(os.environ["MAINTENANCE_RESULTS"]), request, run_url, label=label)
    print(f"Maintenance issue: #{number}")


if __name__ == "__main__":
    main()
