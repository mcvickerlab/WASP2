#!/usr/bin/env python3
"""Produce upstream native release/checksum proposals without modifying pins."""

import hashlib
import json
import os
import re
from pathlib import Path
from urllib.request import Request, urlopen


def fetch(url: str) -> dict:
    headers = {"User-Agent": "WASP2-maintenance"}
    if url.startswith("https://api.github.com/") and os.environ.get("GH_TOKEN"):
        headers["Authorization"] = "Bearer " + os.environ["GH_TOKEN"]
    with urlopen(Request(url, headers=headers), timeout=30) as response:
        return json.load(response)


def main() -> None:
    script = Path("scripts/build_hts_tools.sh").read_text()
    current = re.search(r"^version=(\S+)$", script, re.MULTILINE).group(1)
    proposals = []
    for name in ("htslib", "samtools", "bcftools"):
        release = fetch(f"https://api.github.com/repos/samtools/{name}/releases/latest")
        version = release["tag_name"]
        if re.fullmatch(r"\d+\.\d+(?:\.\d+)?", version) is None:
            raise ValueError(f"Unexpected stable version: {version}")
        asset_name = f"{name}-{version}.tar.bz2"
        asset = next(item for item in release["assets"] if item["name"] == asset_name)
        url = asset["browser_download_url"]
        expected = f"https://github.com/samtools/{name}/releases/download/{version}/{asset_name}"
        if url != expected:
            raise ValueError("Unexpected upstream source URL")
        digest = hashlib.sha256()
        with urlopen(
            Request(url, headers={"User-Agent": "WASP2-maintenance"}), timeout=60
        ) as source:
            for chunk in iter(lambda: source.read(1024 * 1024), b""):
                digest.update(chunk)
        sha = digest.hexdigest()
        upstream = asset.get("digest")
        if upstream is not None and upstream != "sha256:" + sha:
            raise ValueError("Upstream asset checksum mismatch")
        proposals.append(
            {
                "name": name,
                "current": current,
                "available": version,
                "update_available": version != current,
                "url": url,
                "sha256": sha,
                "upstream_digest_verified": upstream is not None,
            }
        )
    wrappers = {}
    for name in ("pysam", "cyvcf2"):
        wrappers[name] = fetch(f"https://pypi.org/pypi/{name}/json")["info"]["version"]
    for name in ("hts-sys", "rust-htslib"):
        wrappers[name] = fetch(f"https://crates.io/api/v1/crates/{name}")["crate"][
            "max_stable_version"
        ]
    print(
        json.dumps(
            {
                "proposals": proposals,
                "published_wrappers": wrappers,
                "policy": "Review embedded native versions and test all artifacts before updating; no forks or automatic merges.",
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
