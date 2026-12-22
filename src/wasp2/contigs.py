"""Fail-closed chromosome/contig naming overlap validation across BAM, VCF, BED, and FASTA inputs."""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

import pysam


class ContigMismatchError(ValueError):
    """Raised when two genomic inputs share zero chromosome/contig names."""


def _normalize_contig_name(name: str) -> str:
    """Normalize common chromosome naming conventions for diagnostic hints only."""
    lowered = name.strip().lower()
    if lowered in ("chrm", "mt", "m"):
        return "m"
    if lowered.startswith("chr"):
        return lowered[3:]
    return lowered


def _format_contig_preview(contigs: list[str], limit: int = 5) -> str:
    preview = ", ".join(repr(c) for c in contigs[:limit])
    extra = len(contigs) - limit
    if extra > 0:
        return f"[{preview}, ... (+{extra} more)]"
    return f"[{preview}]"


def validate_contig_overlap(
    left_label: str,
    left_contigs: Iterable[str],
    right_label: str,
    right_contigs: Iterable[str],
    *,
    allow_empty_right: bool = True,
) -> None:
    """Fail closed when `right_contigs` is non-empty and shares zero contigs with `left_contigs`.

    Subset and partial-overlap inputs are valid and return cleanly.
    """
    left_list = list(dict.fromkeys(str(c) for c in left_contigs if c))
    right_list = list(dict.fromkeys(str(c) for c in right_contigs if c))

    if not right_list:
        if allow_empty_right:
            return
        raise ContigMismatchError(
            f"No contigs found in {right_label} to match {left_label} "
            f"{_format_contig_preview(left_list)}."
        )

    if not left_list:
        raise ContigMismatchError(
            f"No contigs found in {left_label} to match {right_label} "
            f"{_format_contig_preview(right_list)}."
        )

    left_set = set(left_list)
    if any(contig in left_set for contig in right_list):
        return

    norm_left = {_normalize_contig_name(c) for c in left_list}
    norm_right = {_normalize_contig_name(c) for c in right_list}
    if norm_left & norm_right:
        hint = (
            "This looks like a chromosome naming convention mismatch "
            "(e.g. 'chr1' vs '1' or 'chrM' vs 'MT'). Harmonize contig names across "
            "your BAM, VCF, and reference FASTA (e.g. with `bcftools annotate --rename-chrs`)."
        )
    else:
        hint = (
            "Ensure all input files were generated against the same reference genome "
            "assembly and contig naming convention."
        )

    raise ContigMismatchError(
        f"No matching chromosome/contig names between {left_label} "
        f"{_format_contig_preview(left_list)} and {right_label} "
        f"{_format_contig_preview(right_list)}. {hint}"
    )


def read_bam_contigs(bam_file: str | Path) -> tuple[str, ...]:
    """Read reference contig names from a BAM/CRAM/SAM header."""
    with pysam.AlignmentFile(str(bam_file), "rb") as alignment:
        return tuple(alignment.references)


def validate_bam_contigs_against_names(
    bam_file: str | Path,
    contig_names: Iterable[str],
    *,
    right_label: str = "variant file",
    allow_empty_right: bool = True,
) -> None:
    """Validate that a BAM header shares at least one contig with `contig_names`."""
    bam_contigs = read_bam_contigs(bam_file)
    validate_contig_overlap(
        f"BAM ({Path(bam_file).name})",
        bam_contigs,
        right_label,
        contig_names,
        allow_empty_right=allow_empty_right,
    )


def validate_bam_contigs_against_bed(
    bam_file: str | Path,
    bed_file: str | Path,
    *,
    right_label: str = "variant BED",
    allow_empty_right: bool = True,
) -> None:
    """Validate BAM contigs against a BED file with O(1) early exit on the first matching row."""
    bam_contigs = read_bam_contigs(bam_file)
    bam_set = set(bam_contigs)
    unmatched: dict[str, None] = {}

    with Path(bed_file).open("r", encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith(("#", "track", "browser")):
                continue
            chrom = line.split("\t", 1)[0].strip()
            if not chrom:
                continue
            if chrom in bam_set:
                return
            unmatched.setdefault(chrom, None)

    if not unmatched and allow_empty_right:
        return

    validate_contig_overlap(
        f"BAM ({Path(bam_file).name})",
        bam_contigs,
        right_label,
        unmatched.keys(),
        allow_empty_right=allow_empty_right,
    )
