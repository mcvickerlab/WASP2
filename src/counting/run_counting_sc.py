"""Single-cell variant counting pipeline."""

from __future__ import annotations

import re
from pathlib import Path

from wasp2.contigs import validate_bam_contigs_against_bed

from .count_alleles_sc import make_count_matrix

# local imports
from .filter_variant_data import intersect_vcf_region, parse_intersect_region_new, vcf_to_bed
from .run_counting import tempdir_decorator


class WaspCountSC:
    """Container for single-cell WASP counting pipeline configuration.

    Attributes
    ----------
    bam_file : str
        Path to the BAM alignment file.
    variant_file : str
        Path to the variant file (VCF, BCF, or PGEN).
    barcode_file : str
        Path to cell barcode file.
    feature_file : str | None
        Optional path to feature/region file.
    samples : list[str] | None
        List of sample IDs to process.
    out_file : str
        Output file path for AnnData.
    """

    def __init__(
        self,
        bam_file: str,
        variant_file: str,
        barcode_file: str,
        feature_file: str | None,
        samples: str | list[str] | None = None,
        use_region_names: bool = False,
        out_file: str | None = None,
        temp_loc: str | None = None,
    ) -> None:
        # User input files
        self.bam_file = bam_file
        self.variant_file = variant_file
        self.barcode_file = barcode_file

        self.feature_file = feature_file
        self.use_region_names = use_region_names

        # Typer supplies repeated options as a list; normalize each value equally.
        normalized_samples: list[str] | None = None
        if samples is not None:
            normalized_samples = []
            for value in [samples] if isinstance(samples, str) else samples:
                entries = Path(value).read_text().splitlines() if Path(value).is_file() else [value]
                normalized_samples.extend(
                    sample.strip()
                    for entry in entries
                    for sample in entry.split(",")
                    if sample.strip()
                )
        self.samples = normalized_samples

        # parse output?
        self.out_file: str = (
            out_file if out_file is not None else str(Path.cwd() / "allele_counts.h5ad")
        )

        # Failsafe if decorator doesnt create temp_loc
        self.temp_loc: str = temp_loc if temp_loc is not None else str(Path.cwd())

        # Parse variant file prefix (handle VCF, BCF, PGEN)
        variant_name = Path(self.variant_file).name
        if variant_name.endswith(".vcf.gz"):
            variant_prefix = variant_name[:-7]  # Remove .vcf.gz
        elif variant_name.endswith(".pgen"):
            variant_prefix = variant_name[:-5]  # Remove .pgen
        else:
            variant_prefix = re.split(r"\.vcf|\.bcf", variant_name)[0]
        self.variant_prefix = variant_prefix

        # Filtered variant output
        self.vcf_bed = str(Path(self.temp_loc) / f"{variant_prefix}.bed")

        # Parse feature file
        self.feature_type = None

        if self.feature_file is not None:
            f_ext = "".join(Path(self.feature_file).suffixes)

            if re.search(r"\.(.*Peak|bed)(?:\.gz)?$", f_ext, re.I):
                self.feature_type = "regions"
                self.intersect_file = str(
                    Path(self.temp_loc) / f"{variant_prefix}_intersect_regions.bed"
                )
            else:
                raise ValueError(
                    f"Invalid feature file type. Expected BED or MACS2 peak file, got: {self.feature_file}"
                )

        else:
            self.intersect_file = self.vcf_bed


@tempdir_decorator
def run_count_variants_sc(
    bam_file: str,
    variant_file: str,
    barcode_file: str,
    feature_file: str | None = None,
    samples: str | list[str] | None = None,
    use_region_names: bool = False,
    out_file: str | None = None,
    temp_loc: str | None = None,
    biallelic_only: bool = True,
    variants_mode: str = "snv",
    include_indels: bool = False,
    max_indel_len: int = 20,
) -> None:
    """Run single-cell ATAC variant counting pipeline.

    Parameters
    ----------
    bam_file : str
        Path to the BAM alignment file with cell barcodes.
    variant_file : str
        Path to the variant file (VCF, BCF, or PGEN).
    barcode_file : str
        Path to cell barcode file (one barcode per line).
    feature_file : str | None, optional
        Path to feature/region file (BED or MACS2 peak file).
    samples : str | list[str] | None, optional
        Sample ID(s) to process.
    use_region_names : bool, optional
        Whether to use region names from the feature file.
    out_file : str | None, optional
        Output file path. Defaults to 'allele_counts.h5ad'.
    temp_loc : str | None, optional
        Directory for temporary files.

    Returns
    -------
    None
        Results are written to out_file as AnnData.
    """
    if not biallelic_only:
        raise ValueError("Single-cell counting requires biallelic variants")

    effective_mode = variants_mode.strip().lower()
    if effective_mode not in ("snv", "indel", "joint"):
        raise ValueError(f"Unsupported single-cell variants_mode: {variants_mode!r}")
    if include_indels and effective_mode == "snv":
        effective_mode = "joint"
    effective_include_indels = effective_mode in ("indel", "joint")

    # Stores file names
    count_files = WaspCountSC(
        bam_file,
        variant_file,
        barcode_file=barcode_file,
        feature_file=feature_file,
        samples=samples,
        use_region_names=use_region_names,
        out_file=out_file,
        temp_loc=temp_loc,
    )

    # Create intermediary files
    vcf_to_bed(
        vcf_file=count_files.variant_file,
        out_bed=count_files.vcf_bed,
        samples=count_files.samples,
        include_gt=True,
        include_indels=effective_include_indels,
        max_indel_len=max_indel_len,
        biallelic_only=biallelic_only,
    )

    if Path(count_files.bam_file).is_file() and Path(count_files.vcf_bed).is_file():
        validate_bam_contigs_against_bed(
            count_files.bam_file,
            count_files.vcf_bed,
            right_label=f"variants ({Path(count_files.variant_file).name})",
        )

    # Optional feature/region file. When provided, intersect variants with the
    # feature regions (bedtools intersect -a vcf_bed -b feature_file -wb), which
    # adds a `region` column consumed downstream. When None, skip intersection
    # entirely: WaspCountSC.__init__ already sets intersect_file = vcf_bed, so
    # parse_intersect_region_new reads the full variant BED and we count over
    # ALL variants (no `region` column, so make_count_matrix skips uns['feature']).
    if count_files.feature_file is not None:
        intersect_vcf_region(
            vcf_file=count_files.vcf_bed,
            region_file=count_files.feature_file,
            out_file=count_files.intersect_file,
        )

    if Path(count_files.intersect_file).stat().st_size == 0:
        raise ValueError(
            "No variants survived selection/intersection; no count matrix was written."
        )

    df = parse_intersect_region_new(
        intersect_file=count_files.intersect_file,
        samples=count_files.samples,
        use_region_names=use_region_names,
        region_col=None,
    )
    if effective_mode == "indel" and not df.is_empty():
        import polars as pl

        df = df.filter(
            (pl.col("ref").cast(pl.Utf8).str.len_bytes() != 1)
            | (pl.col("alt").cast(pl.Utf8).str.len_bytes() != 1)
        )

    # An untyped empty AnnData cannot satisfy the downstream analysis contract.
    if df.is_empty():
        raise ValueError(
            "No variants survived selection/intersection; no count matrix was written."
        )

    with open(count_files.barcode_file) as file:
        barcodes = [line.strip() for line in file]
    if not barcodes or any(not barcode for barcode in barcodes):
        raise ValueError("Barcode whitelist must contain nonempty barcode lines")
    if len(set(barcodes)) != len(barcodes):
        raise ValueError("Barcode whitelist contains duplicate barcodes")
    bc_dict = {barcode: i for i, barcode in enumerate(barcodes)}

    # Generate Output
    adata = make_count_matrix(
        bam_file=count_files.bam_file,
        df=df,
        bc_dict=bc_dict,
        include_samples=count_files.samples,
    )

    # Write outputs
    adata.write_h5ad(count_files.out_file)
