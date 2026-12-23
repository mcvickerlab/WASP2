#!/usr/bin/env python3
"""Check a public installation's versions and native bulk analysis commands."""

import argparse
import csv
import importlib
import importlib.metadata
import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import sysconfig
import tempfile
from pathlib import Path

CLI_COMMANDS = ("wasp2-count", "wasp2-map", "wasp2-analyze")


def resolve_scripts_dir(executable: str | Path | None = None) -> Path:
    """Locate the directory containing WASP2 console scripts for this interpreter.

    Checks the active interpreter directory first (virtualenvs/Conda), then
    ``sysconfig.get_path("scripts")``. For non-virtualenv interpreters
    (``sys.prefix == sys.base_prefix``), also checks the symlink-resolved
    interpreter directory to handle Wolfi/system Python where
    ``/usr/local/bin/python`` symlinks to ``/usr/bin/python3.13`` while console
    scripts install into ``/usr/bin``. Never falls back to a virtualenv's base
    interpreter or an unrelated directory on ``PATH``.
    """
    exe = Path(sys.executable if executable is None else executable)
    candidates: list[Path] = [exe.parent]
    scripts_path = sysconfig.get_path("scripts")
    if scripts_path:
        candidates.append(Path(scripts_path))
    if sys.prefix == sys.base_prefix:
        try:
            candidates.append(exe.resolve().parent)
        except OSError:
            pass

    seen: set[Path] = set()
    for candidate in candidates:
        if candidate in seen:
            continue
        seen.add(candidate)
        if all((candidate / command).is_file() for command in CLI_COMMANDS):
            return candidate
    return exe.parent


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


def verify_native_capabilities(extension) -> None:
    """Verify required native extension feature gates are compiled in."""
    checker = getattr(extension, "research_linear_enabled", None)
    if not callable(checker):
        raise ValueError("Native extension is missing research_linear_enabled()")
    if checker() is not True:
        raise ValueError("Native extension was built without research-linear support")
    print("PASS: wasp2_rust.research_linear_enabled() is True")


def verify_e2e(bin_dir: Path) -> None:
    """Run a chained synthetic make-reads -> bwa mem -> filter-remapped -> count-variants -> find-imbalance pipeline."""
    for tool in ("bwa", "samtools"):
        if shutil.which(tool) is None:
            raise RuntimeError(f"Required external tool not found on PATH for --e2e: {tool}")

    pysam = importlib.import_module("pysam")
    wasp2_map = str(bin_dir / "wasp2-map")
    wasp2_count = str(bin_dir / "wasp2-count")
    wasp2_analyze = str(bin_dir / "wasp2-analyze")

    with tempfile.TemporaryDirectory(prefix="wasp2-public-e2e-") as directory:
        folder = Path(directory)
        rng = random.Random(20261222)
        chrom = "chr_e2e"
        sequence = "".join(rng.choices("ACGT", k=4000))
        ref_fa = folder / "reference.fa"
        ref_fa.write_text(f">{chrom}\n{sequence}\n")
        pysam.faidx(str(ref_fa))

        # Two heterozygous SNPs: one imbalanced (13:3), one balanced (8:8)
        snps = [
            (500, 13, 3),  # 0-based 500 -> 1-based POS 501
            (1500, 8, 8),  # 0-based 1500 -> 1-based POS 1501
        ]
        vcf_lines = [
            "##fileformat=VCFv4.2",
            f"##contig=<ID={chrom},length={len(sequence)}>",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample1",
        ]
        snp_alleles: dict[int, tuple[str, str]] = {}
        for pos0, _ref_n, _alt_n in snps:
            ref_base = sequence[pos0]
            alt_base = next(base for base in "ACGT" if base != ref_base)
            snp_alleles[pos0] = (ref_base, alt_base)
            vcf_lines.append(f"{chrom}\t{pos0 + 1}\t.\t{ref_base}\t{alt_base}\t.\tPASS\t.\tGT\t0|1")
        vcf_path = folder / "variants.vcf"
        vcf_path.write_text("\n".join(vcf_lines) + "\n")

        header = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": chrom, "LN": len(sequence)}],
        }
        reads = []
        pair_idx = 0

        def add_pair(
            start: int, alt_offset: int | None = None, alt_base: str | None = None
        ) -> None:
            nonlocal pair_idx
            pair_idx += 1
            qname = f"e2e_pair_{pair_idx}"
            for mate, pos in enumerate((start, start + 200)):
                read = pysam.AlignedSegment()
                read.query_name = qname
                read.flag = 99 if mate == 0 else 147
                read.reference_id = read.next_reference_id = 0
                read.reference_start = pos
                read.next_reference_start = start + 200 if mate == 0 else start
                read.template_length = 300 if mate == 0 else -300
                read.mapping_quality = 60
                read.cigarstring = "100M"
                seq = sequence[pos : pos + 100]
                if mate == 0 and alt_offset is not None and alt_base is not None:
                    seq = seq[:alt_offset] + alt_base + seq[alt_offset + 1 :]
                read.query_sequence = seq
                read.query_qualities = pysam.qualitystring_to_array("I" * 100)
                reads.append(read)

        for pos0, ref_n, alt_n in snps:
            _ref_base, alt_base = snp_alleles[pos0]
            start = pos0 - 50
            for _ in range(ref_n):
                add_pair(start)
            for _ in range(alt_n):
                add_pair(start, alt_offset=50, alt_base=alt_base)
        # Add two unaffected read pairs away from both SNPs
        add_pair(2500)
        add_pair(2800)

        input_bam = folder / "input.bam"
        with pysam.AlignmentFile(input_bam, "wb", header=header) as bam_out:
            for read in sorted(reads, key=lambda r: r.reference_start):
                bam_out.write(read)
        pysam.index(str(input_bam))

        mapping_json = folder / "mapping.json"
        subprocess.run(
            [
                wasp2_map,
                "make-reads",
                str(input_bam),
                str(vcf_path),
                "--samples",
                "sample1",
                "--paired",
                "--phased",
                "--out_dir",
                str(folder),
                "--temp_loc",
                str(folder),
                "--out_json",
                str(mapping_json),
            ],
            check=True,
            timeout=120,
            cwd=folder,
            stdout=subprocess.DEVNULL,
        )
        mapping_meta = json.loads(mapping_json.read_text())
        fq1 = Path(mapping_meta["remap_fq1"])
        fq2 = Path(mapping_meta["remap_fq2"])
        if (
            not fq1.exists()
            or fq1.stat().st_size == 0
            or not fq2.exists()
            or fq2.stat().st_size == 0
        ):
            raise ValueError("E2E make-reads produced empty swapped FASTQ files")

        subprocess.run(
            ["bwa", "index", str(ref_fa)],
            check=True,
            timeout=60,
            cwd=folder,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        remapped_sam = folder / "remapped.sam"
        with remapped_sam.open("w") as sam_out:
            subprocess.run(
                ["bwa", "mem", "-I", "300,10,350,250", str(ref_fa), str(fq1), str(fq2)],
                check=True,
                timeout=120,
                cwd=folder,
                stdout=sam_out,
                stderr=subprocess.DEVNULL,
            )
        remapped_bam = folder / "remapped.bam"
        subprocess.run(
            ["samtools", "sort", "-o", str(remapped_bam), str(remapped_sam)],
            check=True,
            timeout=60,
            cwd=folder,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

        filtered_bam = folder / "filtered.bam"
        subprocess.run(
            [
                wasp2_map,
                "filter-remapped",
                str(remapped_bam),
                "--json",
                str(mapping_json),
                "--out_bam",
                str(filtered_bam),
            ],
            check=True,
            timeout=120,
            cwd=folder,
            stdout=subprocess.DEVNULL,
        )
        with pysam.AlignmentFile(filtered_bam) as filtered:
            if not filtered.has_index():
                raise ValueError("E2E filter-remapped did not index filtered BAM")

        counts_tsv = folder / "counts.tsv"
        subprocess.run(
            [
                wasp2_count,
                "count-variants",
                str(filtered_bam),
                str(vcf_path),
                "--samples",
                "sample1",
                "--out",
                str(counts_tsv),
                "--temp_loc",
                str(folder),
            ],
            check=True,
            timeout=120,
            cwd=folder,
            stdout=subprocess.DEVNULL,
        )
        with counts_tsv.open() as handle:
            count_rows = list(csv.DictReader(handle, delimiter="\t"))
        observed_counts = {
            (row["chrom"], int(row["pos"])): (
                int(row["ref_count"]),
                int(row["alt_count"]),
                int(row["other_count"]),
            )
            for row in count_rows
        }
        expected_counts = {
            (chrom, 501): (13, 3, 0),
            (chrom, 1501): (8, 8, 0),
        }
        if observed_counts != expected_counts:
            raise ValueError(
                f"E2E count-variants mismatch: observed {observed_counts}, expected {expected_counts}"
            )

        imbalance_tsv = folder / "imbalance.tsv"
        subprocess.run(
            [
                wasp2_analyze,
                "find-imbalance",
                str(counts_tsv),
                "--phased",
                "--out_file",
                str(imbalance_tsv),
            ],
            check=True,
            timeout=120,
            cwd=folder,
            stdout=subprocess.DEVNULL,
        )
        verify_analysis_output(
            imbalance_tsv,
            {
                f"{chrom}_501": (13, 3, 1),
                f"{chrom}_1501": (8, 8, 1),
            },
        )
        print(
            "PASS: chained E2E make-reads -> bwa mem -> filter-remapped -> count-variants -> find-imbalance"
        )


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--e2e",
        action="store_true",
        help="Run the chained synthetic E2E pipeline (requires bwa and samtools on PATH).",
    )
    return parser.parse_args([] if argv is None else argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    expected = os.environ["EXPECTED_WASP2_VERSION"]
    actual = importlib.metadata.version("wasp2")
    if actual != expected:
        raise ValueError(f"Installed WASP2 {actual}; expected {expected}")
    extension = importlib.import_module("wasp2_rust")
    if getattr(extension, "__version__", None) != expected:
        raise ValueError(f"Native extension version differs from package {expected}")
    print(f"WASP2 {actual}; native extension: {extension.__file__}")
    bin_dir = resolve_scripts_dir()
    for command in CLI_COMMANDS:
        executable = str(bin_dir / command)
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
    verify_native_capabilities(extension)
    verify_analysis(str(bin_dir / "wasp2-analyze"))
    if args.e2e:
        verify_e2e(bin_dir)


if __name__ == "__main__":
    main(sys.argv[1:])
