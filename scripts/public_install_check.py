#!/usr/bin/env python3
"""Check a public installation's versions and native bulk analysis commands."""

import csv
import importlib
import importlib.metadata
import math
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def verify_analysis_output(path: Path, expected: dict[str, tuple[int, int, int]]) -> None:
    """Check independently specified identities/counts and statistical invariants."""
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != len(expected) or {row["region"] for row in rows} != set(expected):
        raise ValueError("Analysis returned missing, duplicate, or unexpected identities")
    for row in rows:
        reference, alternate, snps = expected[row["region"]]
        if tuple(int(row[key]) for key in ("ref_count", "alt_count", "snp_count")) != (
            reference,
            alternate,
            snps,
        ):
            raise ValueError("Analysis returned unexpected allele counts")
        for key in ("mu", "null_ll", "alt_ll", "lrt", "pval", "fdr_pval"):
            if not math.isfinite(float(row[key])):
                raise ValueError(f"Analysis returned nonfinite {key}")
        for key in ("mu", "pval", "fdr_pval"):
            if not 0 <= float(row[key]) <= 1:
                raise ValueError(f"Analysis returned out-of-range {key}")
        lrt = max(0.0, 2 * (float(row["alt_ll"]) - float(row["null_ll"])))
        if not math.isclose(float(row["lrt"]), lrt, rel_tol=1e-8, abs_tol=1e-8):
            raise ValueError("Analysis returned inconsistent likelihood ratio")
        # The survival probability of chi-square(1) is erfc(sqrt(x/2)).
        if not math.isclose(
            float(row["pval"]), math.erfc(math.sqrt(lrt / 2)), rel_tol=1e-7, abs_tol=1e-8
        ):
            raise ValueError("Analysis returned inconsistent chi-square probability")


def verify_analysis(executable: str) -> None:
    """Exercise actual per-variant and grouped ATAC analysis in both phase modes."""
    with tempfile.TemporaryDirectory(prefix="wasp2-public-install-") as directory:
        folder = Path(directory)
        counts = folder / "counts.tsv"
        for mode, options, expected in [
            (
                "variant",
                [],
                {
                    "chr1_101": (18, 2, 1),
                    "chr1_201": (3, 17, 1),
                    "chr1_301": (22, 18, 1),
                    "chr1_401": (25, 15, 1),
                },
            ),
            (
                "region",
                ["--region_col", "region"],
                {"chr1:100-250": (21, 19, 2), "chr1:300-450": (47, 33, 2)},
            ),
        ]:
            # Reuse the same table path and observations, adding feature metadata
            # only for grouped analysis. The default SNV route needs no new flag.
            with counts.open("w") as handle:
                writer = csv.writer(handle, delimiter="\t")
                header = ["ref", "alt", "chrom", "pos", "GT", "ref_count", "alt_count"]
                writer.writerow(header + (["region"] if mode == "region" else []))
                for position, gt, reference, alternate in [
                    (101, "0|1", 18, 2),
                    (201, "1|0", 3, 17),
                    (301, "0|1", 22, 18),
                    (401, "1|0", 25, 15),
                ]:
                    row = ["A", "G", "chr1", position, gt, reference, alternate]
                    if mode == "region":
                        row.append("chr1:100-250" if position < 300 else "chr1:300-450")
                    writer.writerow(row)
            for phased in (False, True):
                output = folder / f"{mode}-{phased}.tsv"
                subprocess.run(
                    [
                        executable,
                        "find-imbalance",
                        str(counts),
                        *options,
                        *(["--phased"] if phased else []),
                        "--out_file",
                        str(output),
                    ],
                    check=True,
                    timeout=120,
                    cwd=folder,
                    stdout=subprocess.DEVNULL,
                )
                verify_analysis_output(output, expected)
                print(f"PASS: public {mode} analysis, phased={phased}")


def main() -> None:
    expected = os.environ["EXPECTED_WASP2_VERSION"]
    actual = importlib.metadata.version("wasp2")
    if actual != expected:
        raise ValueError(f"Installed WASP2 {actual}; expected {expected}")
    extension = importlib.import_module("wasp2_rust")
    if getattr(extension, "__version__", None) != expected:
        raise ValueError(f"Native extension version differs from package {expected}")
    print(f"WASP2 {actual}; native extension: {extension.__file__}")
    for command in ("wasp2-count", "wasp2-map", "wasp2-analyze"):
        executable = str(Path(sys.executable).parent / command)
        version = subprocess.check_output(
            [executable, "--version"], text=True, timeout=60, stderr=subprocess.STDOUT
        )
        versions = [
            match[1]
            for line in version.splitlines()
            if (match := re.fullmatch(r"\s*[│|]?\s*WASP2\s*[│|:]?\s+([^\s│|]+)\s*[│|]?\s*", line))
        ]
        if versions != [expected]:
            raise ValueError(f"{command} reports unexpected version: {version.strip()}")
        subprocess.run([executable, "--help"], check=True, timeout=60, stdout=subprocess.DEVNULL)
        print(version.strip())
    verify_analysis(str(Path(sys.executable).parent / "wasp2-analyze"))


if __name__ == "__main__":
    main()
