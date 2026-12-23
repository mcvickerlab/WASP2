#!/usr/bin/env python3
"""Verify scheduled GitHub Actions workflow liveness and optionally send a dead-man ping.

Checks all five scheduled workflows in `.github/workflows/`:
- `maintenance.yml` (daily/weekly/monthly)
- `acceptance-report.yml` (weekly; requires latest completed scheduled run to succeed)
- `ci-extended.yml` (weekly; requires latest completed scheduled run to succeed)
- `codeql.yml` (weekly)
- `security.yml` (weekly)

When all checks pass and `WASP2_HEARTBEAT_PING_URL` is configured, sends an HTTPS
GET ping to detect silent 60-day GitHub Actions schedule auto-disabling.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from datetime import datetime, timedelta, timezone
from typing import Any
from urllib.parse import urlparse
from urllib.request import Request, urlopen

REPO_RE = re.compile(r"^[\w.-]+/[\w.-]+$")

# (workflow_file, max_age_days, require_success)
SCHEDULED_WORKFLOWS: tuple[tuple[str, int, bool], ...] = (
    ("maintenance.yml", 3, False),
    ("acceptance-report.yml", 9, True),
    ("ci-extended.yml", 9, True),
    ("codeql.yml", 9, False),
    ("security.yml", 9, False),
)


def parse_utc(timestamp: str) -> datetime:
    """Parse an ISO-8601 UTC timestamp into a timezone-aware datetime."""
    normalized = timestamp.strip()
    if normalized.endswith("Z"):
        normalized = normalized[:-1] + "+00:00"
    parsed = datetime.fromisoformat(normalized)
    if parsed.tzinfo is None:
        return parsed.replace(tzinfo=timezone.utc)
    return parsed.astimezone(timezone.utc)


def evaluate_workflow_runs(
    workflow: str,
    runs: list[dict[str, Any]],
    *,
    max_age_days: int,
    require_success: bool,
    now: datetime | None = None,
) -> dict[str, Any]:
    """Validate freshness (and optionally success conclusion) for one scheduled workflow."""
    current_time = now or datetime.now(timezone.utc)
    scheduled = [run for run in runs if run.get("event") == "schedule" and run.get("created_at")]
    scheduled.sort(key=lambda item: parse_utc(str(item["created_at"])), reverse=True)
    if not scheduled:
        raise ValueError(f"{workflow}: no scheduled runs found")

    cutoff = current_time - timedelta(days=max_age_days)
    recent = [run for run in scheduled if parse_utc(str(run["created_at"])) >= cutoff]
    if not recent:
        newest = scheduled[0]
        raise ValueError(
            f"{workflow}: latest scheduled run ({newest['created_at']}) is older than {max_age_days} days"
        )

    if require_success:
        completed = [run for run in recent if run.get("status") == "completed"]
        if not completed:
            raise ValueError(
                f"{workflow}: no completed scheduled run within the last {max_age_days} days"
            )
        latest = completed[0]
        if latest.get("conclusion") != "success":
            raise ValueError(
                f"{workflow}: latest completed scheduled run #{latest.get('id')} "
                f"concluded with {latest.get('conclusion')!r} (expected 'success')"
            )
        return {
            "workflow": workflow,
            "status": "ok",
            "run_id": latest.get("id"),
            "created_at": latest.get("created_at"),
            "conclusion": latest.get("conclusion"),
        }

    latest = recent[0]
    if latest.get("status") == "completed" and latest.get("conclusion") in {"skipped", "cancelled"}:
        raise ValueError(
            f"{workflow}: latest scheduled run #{latest.get('id')} concluded with "
            f"{latest.get('conclusion')!r}"
        )
    return {
        "workflow": workflow,
        "status": "ok",
        "run_id": latest.get("id"),
        "created_at": latest.get("created_at"),
        "run_status": latest.get("status"),
        "conclusion": latest.get("conclusion"),
    }


def fetch_workflow_runs(repository: str, workflow: str, token: str) -> list[dict[str, Any]]:
    """Fetch recent scheduled runs for a workflow from GitHub Actions REST API."""
    if REPO_RE.fullmatch(repository) is None:
        raise ValueError(f"Invalid GitHub repository: {repository!r}")
    url = (
        f"https://api.github.com/repos/{repository}/actions/workflows/"
        f"{workflow}/runs?event=schedule&per_page=10"
    )
    req = Request(
        url,
        headers={
            "Authorization": f"Bearer {token}",
            "Accept": "application/vnd.github+json",
        },
    )
    with urlopen(req, timeout=30) as response:
        payload = json.load(response)
    return list(payload.get("workflow_runs") or [])


def send_heartbeat_ping(ping_url: str) -> str:
    """Send an HTTPS GET ping to an optional external dead-man's-switch monitor."""
    parsed = urlparse(ping_url)
    if parsed.scheme != "https" or not parsed.netloc:
        raise ValueError("WASP2_HEARTBEAT_PING_URL must be a valid https:// URL")
    req = Request(ping_url, method="GET", headers={"User-Agent": "wasp2-workflow-heartbeat"})
    with urlopen(req, timeout=20) as response:
        status = getattr(response, "status", 200)
        if not 200 <= int(status) < 400:
            raise ValueError(f"Heartbeat ping to {parsed.netloc} returned HTTP {status}")
    return parsed.netloc


def check_all(
    repository: str,
    token: str,
    *,
    workflows: tuple[tuple[str, int, bool], ...] = SCHEDULED_WORKFLOWS,
    ping_url: str | None = None,
    now: datetime | None = None,
) -> dict[str, Any]:
    """Verify all scheduled workflows and send optional dead-man ping only when all succeed."""
    if REPO_RE.fullmatch(repository) is None:
        raise ValueError(f"Invalid GitHub repository: {repository!r}")

    results: dict[str, Any] = {}
    errors: list[str] = []
    for workflow, max_age_days, require_success in workflows:
        try:
            runs = fetch_workflow_runs(repository, workflow, token)
            results[workflow] = evaluate_workflow_runs(
                workflow,
                runs,
                max_age_days=max_age_days,
                require_success=require_success,
                now=now,
            )
        except Exception as exc:
            results[workflow] = {"workflow": workflow, "status": "failed", "error": str(exc)}
            errors.append(str(exc))

    if errors:
        raise ValueError("Scheduled workflow heartbeat failed:\n- " + "\n- ".join(errors))

    ping_host: str | None = None
    cleaned_ping = (ping_url or "").strip()
    if cleaned_ping:
        ping_host = send_heartbeat_ping(cleaned_ping)

    return {
        "status": "ok",
        "workflows": results,
        "ping_host": ping_host,
    }


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repository",
        default=os.environ.get("GITHUB_REPOSITORY", "mcvickerlab/WASP2"),
        help="GitHub repository in owner/name format.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print structured JSON output.",
    )
    return parser.parse_args([] if argv is None else argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    token = os.environ["GH_TOKEN"]
    report = check_all(
        args.repository,
        token,
        ping_url=os.environ.get("WASP2_HEARTBEAT_PING_URL"),
    )
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        for workflow, detail in report["workflows"].items():
            conclusion = detail.get("conclusion") or detail.get("run_status") or "ok"
            print(f"OK: {workflow} (run #{detail.get('run_id')}, {conclusion})")
        if report["ping_host"]:
            print(f"OK: heartbeat ping sent to {report['ping_host']}")


if __name__ == "__main__":
    main(sys.argv[1:])
