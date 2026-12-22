#!/usr/bin/env python3
"""Verify cross-channel release synchronization for WASP2.

Checks that the latest published stable release agrees across:
1. GitHub Release (`releases/latest`)
2. PyPI JSON metadata (`pypi.org/pypi/wasp2/json`)
3. GHCR container tags (`:<version>` and `:latest` manifest digests match)
4. GitHub Pages documentation (`WASP2 v<version> documentation`)
5. Bioconda (`api.anaconda.org/package/bioconda/wasp2`), with a configurable
   grace window after the GitHub Release publication timestamp.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from datetime import datetime, timedelta, timezone
from typing import Any
from urllib.parse import quote
from urllib.request import Request, urlopen

SEMVER_RE = re.compile(r"^\d+\.\d+\.\d+$")
REPO_RE = re.compile(r"^[\w.-]+/[\w.-]+$")
DIGEST_RE = re.compile(r"^sha256:[0-9a-f]{64}$")

OCI_MANIFEST_ACCEPT = ", ".join(
    [
        "application/vnd.oci.image.index.v1+json",
        "application/vnd.docker.distribution.manifest.list.v2+json",
        "application/vnd.oci.image.manifest.v1+json",
        "application/vnd.docker.distribution.manifest.v2+json",
    ]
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


def _fetch_json(url: str, headers: dict[str, str] | None = None, timeout: int = 30) -> Any:
    req = Request(url, headers=headers or {})
    with urlopen(req, timeout=timeout) as response:
        return json.load(response)


def _fetch_text(url: str, headers: dict[str, str] | None = None, timeout: int = 30) -> str:
    req = Request(url, headers=headers or {})
    with urlopen(req, timeout=timeout) as response:
        return response.read().decode("utf-8", errors="replace")


def check_github_release(
    repository: str,
    expected_version: str | None = None,
    token: str | None = None,
) -> dict[str, Any]:
    """Resolve and validate the latest published stable GitHub Release."""
    if REPO_RE.fullmatch(repository) is None:
        raise ValueError(f"Invalid GitHub repository: {repository!r}")
    if expected_version is not None and SEMVER_RE.fullmatch(expected_version) is None:
        raise ValueError(f"Invalid semantic version: {expected_version!r}")

    headers = {"Accept": "application/vnd.github+json"}
    if token:
        headers["Authorization"] = f"Bearer {token}"

    release = _fetch_json(f"https://api.github.com/repos/{repository}/releases/latest", headers)
    tag = str(release.get("tag_name") or "")
    if (
        release.get("draft")
        or release.get("prerelease")
        or not re.fullmatch(r"v\d+\.\d+\.\d+", tag)
    ):
        raise ValueError(f"GitHub latest release is not a published stable semver tag: {tag!r}")
    version = tag[1:]
    if expected_version is not None and version != expected_version:
        raise ValueError(f"GitHub latest release is {version}, expected {expected_version}")
    published_at = release.get("published_at") or release.get("created_at")
    return {
        "channel": "github_release",
        "status": "ok",
        "version": version,
        "tag": tag,
        "published_at": published_at,
    }


def check_pypi(version: str, package: str = "wasp2") -> dict[str, Any]:
    """Verify PyPI latest version and non-yanked release artifacts."""
    data = _fetch_json(
        f"https://pypi.org/pypi/{quote(package, safe='')}/json",
        headers={"Accept": "application/json"},
    )
    info_version = str(data.get("info", {}).get("version") or "")
    if info_version != version:
        raise ValueError(f"PyPI info.version is {info_version!r}, expected {version!r}")
    files = data.get("releases", {}).get(version, [])
    active_files = [entry for entry in files if not entry.get("yanked")]
    if not active_files:
        raise ValueError(f"PyPI release {version} has no active (non-yanked) files")
    return {
        "channel": "pypi",
        "status": "ok",
        "version": info_version,
        "file_count": len(active_files),
    }


def _ghcr_manifest_digest(image_repo: str, tag: str, token: str) -> str:
    req = Request(
        f"https://ghcr.io/v2/{image_repo}/manifests/{quote(tag, safe='')}",
        method="HEAD",
        headers={
            "Authorization": f"Bearer {token}",
            "Accept": OCI_MANIFEST_ACCEPT,
        },
    )
    with urlopen(req, timeout=30) as response:
        digest = response.headers.get("Docker-Content-Digest") or ""
    if DIGEST_RE.fullmatch(digest) is None:
        raise ValueError(f"GHCR {image_repo}:{tag} returned invalid manifest digest: {digest!r}")
    return digest


def check_ghcr(version: str, image: str = "ghcr.io/mcvickerlab/wasp2") -> dict[str, Any]:
    """Verify GHCR `:<version>` and `:latest` resolve to the exact same digest."""
    prefix = "ghcr.io/"
    if not image.startswith(prefix):
        raise ValueError(f"Expected a ghcr.io image reference, got {image!r}")
    image_repo = image[len(prefix) :].strip("/").lower()
    if REPO_RE.fullmatch(image_repo) is None:
        raise ValueError(f"Invalid GHCR repository path: {image_repo!r}")

    token_url = f"https://ghcr.io/token?service=ghcr.io&scope=repository:{image_repo}:pull"
    token_data = _fetch_json(token_url)
    oci_token = str(token_data.get("token") or "")
    if not oci_token:
        raise ValueError(f"GHCR token endpoint returned no bearer token for {image_repo}")

    version_digest = _ghcr_manifest_digest(image_repo, version, oci_token)
    latest_digest = _ghcr_manifest_digest(image_repo, "latest", oci_token)
    if version_digest != latest_digest:
        raise ValueError(
            f"GHCR digest mismatch: {image}:{version} ({version_digest}) != "
            f"{image}:latest ({latest_digest})"
        )
    return {
        "channel": "ghcr",
        "status": "ok",
        "version": version,
        "digest": version_digest,
    }


def check_docs(
    version: str, docs_url: str = "https://mcvickerlab.github.io/WASP2/"
) -> dict[str, Any]:
    """Verify GitHub Pages displays the expected `WASP2 v<version> documentation` banner."""
    html = _fetch_text(docs_url)
    marker = f"WASP2 v{version} documentation"
    if marker not in html:
        raise ValueError(f"Documentation at {docs_url} does not contain {marker!r}")
    return {
        "channel": "docs",
        "status": "ok",
        "version": version,
        "url": docs_url,
    }


def check_bioconda(
    version: str,
    published_at: str | None = None,
    grace_days: int = 7,
    now: datetime | None = None,
    package: str = "wasp2",
) -> dict[str, Any]:
    """Verify Bioconda version with an explicit post-release grace window."""
    data = _fetch_json(
        f"https://api.anaconda.org/package/bioconda/{quote(package, safe='')}",
        headers={"Accept": "application/json"},
    )
    latest = str(data.get("latest_version") or "")
    versions = [str(item) for item in data.get("versions", [])]
    if latest == version and version in versions:
        return {
            "channel": "bioconda",
            "status": "ok",
            "version": latest,
        }

    current_time = now or datetime.now(timezone.utc)
    if published_at:
        age = current_time - parse_utc(published_at)
        if age < timedelta(days=grace_days):
            remaining = timedelta(days=grace_days) - age
            return {
                "channel": "bioconda",
                "status": "grace_window",
                "version": latest or "missing",
                "expected": version,
                "grace_days": grace_days,
                "age_hours": round(age.total_seconds() / 3600.0, 2),
                "remaining_hours": round(remaining.total_seconds() / 3600.0, 2),
            }

    raise ValueError(
        f"Bioconda latest_version is {latest!r} (expected {version!r}) "
        f"and the {grace_days}-day propagation grace window has expired"
    )


def verify_all(
    *,
    repository: str = "mcvickerlab/WASP2",
    expected_version: str | None = None,
    token: str | None = None,
    image: str = "ghcr.io/mcvickerlab/wasp2",
    docs_url: str = "https://mcvickerlab.github.io/WASP2/",
    skip_bioconda: bool = False,
    skip_docs: bool = False,
    bioconda_grace_days: int = 7,
    now: datetime | None = None,
) -> dict[str, Any]:
    """Run all configured channel synchronization checks and return a structured report."""
    gh = check_github_release(repository, expected_version=expected_version, token=token)
    version = gh["version"]
    results: dict[str, Any] = {"github_release": gh}
    errors: list[str] = []

    checks = [
        ("pypi", lambda: check_pypi(version)),
        ("ghcr", lambda: check_ghcr(version, image=image)),
    ]
    if not skip_docs:
        checks.append(("docs", lambda: check_docs(version, docs_url=docs_url)))
    if not skip_bioconda:
        checks.append(
            (
                "bioconda",
                lambda: check_bioconda(
                    version,
                    published_at=gh.get("published_at"),
                    grace_days=bioconda_grace_days,
                    now=now,
                ),
            )
        )

    for name, fn in checks:
        try:
            results[name] = fn()
        except Exception as exc:
            results[name] = {"channel": name, "status": "failed", "error": str(exc)}
            errors.append(f"{name}: {exc}")

    report = {
        "version": version,
        "status": "failed" if errors else "ok",
        "channels": results,
        "errors": errors,
    }
    if errors:
        raise ValueError("Release channel synchronization failed:\n- " + "\n- ".join(errors))
    return report


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repository",
        default=os.environ.get("GITHUB_REPOSITORY", "mcvickerlab/WASP2"),
        help="GitHub repository in owner/name format.",
    )
    parser.add_argument(
        "--expected-version",
        default=None,
        help="Expected semantic version (X.Y.Z); defaults to GitHub latest release.",
    )
    parser.add_argument(
        "--image",
        default="ghcr.io/mcvickerlab/wasp2",
        help="GHCR image repository to check for :<version> and :latest digest equality.",
    )
    parser.add_argument(
        "--docs-url",
        default="https://mcvickerlab.github.io/WASP2/",
        help="GitHub Pages documentation root URL.",
    )
    parser.add_argument(
        "--skip-bioconda",
        action="store_true",
        help="Skip Bioconda channel check (used immediately after release publication).",
    )
    parser.add_argument(
        "--skip-docs",
        action="store_true",
        help="Skip GitHub Pages documentation version check.",
    )
    parser.add_argument(
        "--bioconda-grace-days",
        type=int,
        default=7,
        help="Days after GitHub Release publication before Bioconda lag fails.",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print structured JSON output.",
    )
    return parser.parse_args([] if argv is None else argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    report = verify_all(
        repository=args.repository,
        expected_version=args.expected_version,
        token=os.environ.get("GH_TOKEN"),
        image=args.image,
        docs_url=args.docs_url,
        skip_bioconda=args.skip_bioconda,
        skip_docs=args.skip_docs,
        bioconda_grace_days=args.bioconda_grace_days,
    )
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        for name, detail in report["channels"].items():
            status = detail["status"].upper()
            extra = detail.get("digest") or detail.get("version") or ""
            print(f"{status}: {name} ({extra})")


if __name__ == "__main__":
    main(sys.argv[1:])
