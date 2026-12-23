"""Offline execution tests for documented WASP2 bulk, cohort, joint, and single-cell workflows."""

from __future__ import annotations

import json
import re
from pathlib import Path

import anndata as ad
import pandas as pd
import pysam
import pytest
from typer.testing import CliRunner

from analysis.__main__ import app as analyze_app
from counting.__main__ import app as count_app
from mapping.__main__ import app as map_app

SHARED_DATA = Path(__file__).resolve().parent / "shared_data"
_ANSI_RE = re.compile(r"\x1b\[[0-9;]*m")


def _invoke(app, args: list[str]):
    runner = CliRunner(env={"COLUMNS": "200", "NO_COLOR": "1"})
    result = runner.invoke(app, args)
    clean_output = _ANSI_RE.sub("", result.output)
    assert result.exit_code == 0, (
        f"CLI failed ({result.exit_code}):\n{clean_output}\n{result.exception}"
    )
    return result, clean_output


def _write_indexed_vcf(
    path: Path,
    contigs: list[tuple[str, int]],
    records: list[tuple[str, int, str, str, str]],
    sample: str = "SAMPLE1",
) -> Path:
    lines = ["##fileformat=VCFv4.2"]
    for cname, clen in contigs:
        lines.append(f"##contig=<ID={cname},length={clen}>")
    lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    lines.append(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")
    for chrom, pos, ref, alt, gt in records:
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t100\tPASS\t.\tGT\t{gt}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return Path(pysam.tabix_index(str(path), preset="vcf", force=True))


def test_doc_bulk_snv_and_pandas_postproc(tmp_path: Path) -> None:
    """Execute documented bulk SNV make-reads, BED/GTF counting, single/linear AI, and pandas snippet."""
    bam = str(SHARED_DATA / "sample1.bam")
    vcf = str(SHARED_DATA / "variants.vcf.gz")
    regions = str(SHARED_DATA / "regions.bed")
    gtf = str(SHARED_DATA / "annotation.gtf")

    wasp_dir = tmp_path / "wasp_snv"
    _invoke(
        map_app,
        [
            "make-reads",
            bam,
            vcf,
            "--samples",
            "sample1",
            "--out_dir",
            str(wasp_dir),
            "--threads",
            "1",
        ],
    )
    bundle_json = wasp_dir / "sample1_wasp_data_files.json"
    assert bundle_json.is_file()
    bundle = json.loads(bundle_json.read_text(encoding="utf-8"))
    for key in ("to_remap_bam", "keep_bam", "remap_fq1", "remap_fq2"):
        assert Path(bundle[key]).is_file(), f"Missing make-reads output {key}: {bundle[key]}"

    atac_counts = tmp_path / "allele_counts_atac.tsv"
    rna_counts = tmp_path / "allele_counts_rna.tsv"
    _invoke(
        count_app,
        [
            "count-variants",
            bam,
            vcf,
            "--samples",
            "sample1",
            "--region",
            regions,
            "--out_file",
            str(atac_counts),
        ],
    )
    _invoke(
        count_app,
        [
            "count-variants",
            bam,
            vcf,
            "--samples",
            "sample1",
            "--region",
            gtf,
            "--out_file",
            str(rna_counts),
        ],
    )
    assert atac_counts.is_file() and rna_counts.is_file()

    ai_single = tmp_path / "ai_results_single.tsv"
    ai_linear = tmp_path / "ai_results_linear.tsv"
    _invoke(
        analyze_app,
        [
            "find-imbalance",
            str(atac_counts),
            "--min",
            "2",
            "--pseudocount",
            "1",
            "--model",
            "single",
            "--phased",
            "--out_file",
            str(ai_single),
        ],
    )
    _invoke(
        analyze_app,
        [
            "find-imbalance",
            str(atac_counts),
            "--min",
            "2",
            "--pseudocount",
            "1",
            "--model",
            "linear",
            "--phased",
            "--out_file",
            str(ai_linear),
        ],
    )

    # Documented pandas post-processing snippet from docs/source/tutorials/bulk_workflow.rst.
    results = pd.read_csv(ai_single, sep="\t")
    expected_cols = [
        "region",
        "ref_count",
        "alt_count",
        "N",
        "snp_count",
        "null_ll",
        "alt_ll",
        "mu",
        "lrt",
        "pval",
        "fdr_pval",
    ]
    assert list(results.columns) == expected_cols
    assert len(results) > 0
    significant = results.loc[results["fdr_pval"] < 0.05]
    sig_out = tmp_path / "significant_ai.tsv"
    significant.to_csv(sig_out, sep="\t", index=False)
    assert sig_out.is_file()
    assert len(pd.read_csv(ai_linear, sep="\t")) == len(results)


def test_doc_cohort_and_per_donor_workflow(tmp_path: Path) -> None:
    """Execute documented count-cohort -> find-imbalance --scope per-donor (snv and linear feature)."""
    vcf = str(SHARED_DATA / "variants.vcf.gz")
    regions = str(SHARED_DATA / "regions.bed")
    donors_tsv = tmp_path / "donors.tsv"
    donors_tsv.write_text(
        "donor_id\tvcf_sample\tbam\n"
        f"donor1\tsample1\t{SHARED_DATA / 'sample1.bam'}\n"
        f"donor2\tsample2\t{SHARED_DATA / 'sample2.bam'}\n"
        f"donor3\tsample3\t{SHARED_DATA / 'sample3.bam'}\n",
        encoding="utf-8",
    )

    cohort_snv = tmp_path / "cohort_snv"
    _invoke(
        count_app,
        [
            "count-cohort",
            str(donors_tsv),
            vcf,
            str(cohort_snv),
            "--unit",
            "snv",
            "--regions",
            regions,
        ],
    )
    for fname in ("counts.tsv.gz", "donors.tsv", "count_manifest.json"):
        assert (cohort_snv / fname).is_file()

    snv_out = tmp_path / "atac_snv_results.tsv"
    _invoke(
        analyze_app,
        [
            "find-imbalance",
            str(cohort_snv),
            "--scope",
            "per-donor",
            "--unit",
            "snv",
            "--min",
            "2",
            "--min-donor-observations",
            "3",
            "-o",
            str(snv_out),
        ],
    )
    for suffix in ("", ".dispersion.tsv", ".qc.tsv", ".provenance.json"):
        path = snv_out if not suffix else snv_out.with_suffix(suffix)
        assert path.is_file(), f"Missing per-donor SNV artifact: {path}"
    assert len(pd.read_csv(snv_out, sep="\t")) > 0

    cohort_feat = tmp_path / "cohort_feature"
    _invoke(
        count_app,
        [
            "count-cohort",
            str(donors_tsv),
            vcf,
            str(cohort_feat),
            "--unit",
            "feature",
            "--regions",
            regions,
        ],
    )
    feat_out = tmp_path / "atac_feature_results.tsv"
    _invoke(
        analyze_app,
        [
            "find-imbalance",
            str(cohort_feat),
            "--scope",
            "per-donor",
            "--unit",
            "feature",
            "--model",
            "linear",
            "--phased",
            "--min",
            "2",
            "--min-donor-observations",
            "3",
            "-o",
            str(feat_out),
        ],
    )
    for suffix in ("", ".dispersion.tsv", ".qc.tsv", ".provenance.json"):
        path = feat_out if not suffix else feat_out.with_suffix(suffix)
        assert path.is_file(), f"Missing per-donor feature artifact: {path}"
    prov = json.loads(feat_out.with_suffix(".provenance.json").read_text(encoding="utf-8"))
    assert prov["software"]["research_linear"] is True


def test_doc_bulk_joint_snv_indel_workflow(tmp_path: Path) -> None:
    """Execute documented --variants joint workflow offline (no bwa via --bam-unclipped-fallback)."""
    left = "TGCACGATCTGAGTTACCGGTATACAGTGACTTCGACCAAGCTACTGTCGGTACGTAAGCTACC"
    right = "ACACACACACACACGGCTAGATCGTGTTAAGGCTGCAAGCTACTGTGCGCCTGATTGGTACGTAAGCTACC"
    contig_seq = ("G" * (100 - len(left)) + left + "T" + right).ljust(300, "A")

    ref_fa = tmp_path / "genome.fa"
    ref_fa.write_text(f">chr1\n{contig_seq}\n>chr2\n{contig_seq}\n", encoding="utf-8")
    pysam.faidx(str(ref_fa))

    snv_pos, snv_ref, snv_alt = 95, contig_seq[94], ("C" if contig_seq[94] != "C" else "G")
    indel_pos, indel_ref, indel_alt = 101, "T", "TAC"
    vcf_gz = _write_indexed_vcf(
        tmp_path / "joint.vcf",
        [("chr1", 300), ("chr2", 300)],
        [
            ("chr1", snv_pos, snv_ref, snv_alt, "1|0"),
            ("chr1", indel_pos, indel_ref, indel_alt, "0|1"),
            ("chr2", snv_pos, snv_ref, snv_alt, "1|0"),
            ("chr2", indel_pos, indel_ref, indel_alt, "0|1"),
        ],
    )
    peaks_bed = tmp_path / "peaks.bed"
    peaks_bed.write_text("chr1\t70\t170\tpeak1\nchr2\t70\t170\tpeak2\n", encoding="utf-8")

    # Construct paired-end reads carrying REF/ALT alleles across both contigs.
    r1_ref = contig_seq[82:131]
    r1_alt_indel = contig_seq[82:101] + "AC" + contig_seq[101:131]
    r1_alt_snv = r1_ref[:12] + snv_alt + r1_ref[13:]
    r2_seq = contig_seq[140:189]

    bam_path = tmp_path / "sample.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "chr1", "LN": 300}, {"SN": "chr2", "LN": 300}],
    }
    with pysam.AlignmentFile(bam_path, "wb", header=header) as out:
        for tid, cname in enumerate(("chr1", "chr2")):
            # Write R1 records at pos 82, then R2 mates at pos 140 (coordinate-sorted).
            templates = (
                [(f"{cname}_ref_{i}", r1_ref, "49M") for i in range(6)]
                + [(f"{cname}_ins_{i}", r1_alt_indel, "19M2I30M") for i in range(6)]
                + [(f"{cname}_snv_{i}", r1_alt_snv, "49M") for i in range(4)]
            )
            for qname, seq, cigar in templates:
                r1 = pysam.AlignedSegment(out.header)
                r1.query_name = qname
                r1.query_sequence = seq
                r1.flag = 99
                r1.reference_id = tid
                r1.reference_start = 82
                r1.mapping_quality = 60
                r1.cigarstring = cigar
                r1.next_reference_id = tid
                r1.next_reference_start = 140
                r1.template_length = 107
                r1.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
                out.write(r1)
            for qname, _, _ in templates:
                r2 = pysam.AlignedSegment(out.header)
                r2.query_name = qname
                r2.query_sequence = r2_seq
                r2.flag = 147
                r2.reference_id = tid
                r2.reference_start = 140
                r2.mapping_quality = 60
                r2.cigarstring = "49M"
                r2.next_reference_id = tid
                r2.next_reference_start = 82
                r2.template_length = -107
                r2.query_qualities = pysam.qualitystring_to_array("I" * len(r2_seq))
                out.write(r2)
    pysam.index(str(bam_path))

    # Step 1: make-reads --variants joint --bam-unclipped-fallback (no bwa needed).
    wasp_joint = tmp_path / "wasp_joint"
    _invoke(
        map_app,
        [
            "make-reads",
            str(bam_path),
            str(vcf_gz),
            "--samples",
            "SAMPLE1",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--bam-unclipped-fallback",
            "--out_dir",
            str(wasp_joint),
            "--threads",
            "1",
        ],
    )
    joint_json = wasp_joint / "sample_wasp_data_files.json"
    assert joint_json.is_file()
    joint_bundle = json.loads(joint_json.read_text(encoding="utf-8"))
    assert Path(joint_bundle["remap_fq1"]).stat().st_size > 0

    # Step 2: direct joint SNV + indel counting (ordinary indexed BAM, no bwa needed).
    joint_counts = tmp_path / "joint_counts.tsv"
    _invoke(
        count_app,
        [
            "count-variants",
            str(bam_path),
            str(vcf_gz),
            "--samples",
            "SAMPLE1",
            "--variants",
            "joint",
            "--reference",
            str(ref_fa),
            "--region",
            str(peaks_bed),
            "--out_file",
            str(joint_counts),
        ],
    )
    counts_df = pd.read_csv(joint_counts, sep="\t")
    assert set(counts_df["pos"]) == {snv_pos, indel_pos}
    assert Path(f"{joint_counts}.evidence.tsv").is_file()

    # Step 3: single, linear, and experimental LOCO context calibration + pandas snippet.
    ai_single = tmp_path / "joint_ai_single.tsv"
    ai_linear = tmp_path / "joint_ai_linear.tsv"
    ai_loco = tmp_path / "joint_ai_loco.tsv"
    _invoke(
        analyze_app,
        [
            "find-imbalance",
            str(joint_counts),
            "--min",
            "4",
            "--pseudocount",
            "1",
            "--model",
            "single",
            "--phased",
            "--out_file",
            str(ai_single),
        ],
    )
    _invoke(
        analyze_app,
        [
            "find-imbalance",
            str(joint_counts),
            "--min",
            "4",
            "--pseudocount",
            "1",
            "--model",
            "linear",
            "--phased",
            "--out_file",
            str(ai_linear),
        ],
    )
    _invoke(
        analyze_app,
        [
            "find-imbalance",
            str(joint_counts),
            "--min",
            "4",
            "--experimental-context-calibration",
            "--reference",
            str(ref_fa),
            "--calibration-mode",
            "loco-in-assay",
            "--out_file",
            str(ai_loco),
        ],
    )
    assert len(pd.read_csv(ai_single, sep="\t")) == 2
    assert len(pd.read_csv(ai_linear, sep="\t")) == 2
    assert ai_loco.is_file()
    assert (tmp_path / "joint_ai_loco.context_calibration_audit.json").is_file()


def _run_sc_tutorial_pipeline(tmp_path: Path) -> tuple[Path, Path, Path]:
    """Build synthetic CB-tagged scATAC inputs and run count-variants-sc, find-imbalance-sc, compare-imbalance."""
    contig_seq = ("ACGT" * 200)[:800]
    sites = [
        ("chr1", 150, contig_seq[149], "T" if contig_seq[149] != "T" else "A", "0|1"),
        ("chr1", 450, contig_seq[449], "C" if contig_seq[449] != "C" else "G", "0|1"),
    ]
    vcf_gz = _write_indexed_vcf(tmp_path / "sc.vcf", [("chr1", 800)], sites)
    peaks_bed = tmp_path / "peaks.bed"
    peaks_bed.write_text("chr1\t100\t220\tpeak_A\nchr1\t400\t520\tpeak_B\n", encoding="utf-8")

    b_cells = ["AAACCCAAGAAACACT-1", "AAACCCAAGAAAGCGA-1", "AAACCCAAGAACACGT-1"]
    t_cells = ["TTTGTTGCAAACCTAC-1", "TTTGTTGCAAAGTCAA-1", "TTTGTTGCAAATCGTC-1"]
    barcodes_txt = tmp_path / "barcodes.txt"
    barcode_groups = tmp_path / "barcode_groups.tsv"
    barcodes_txt.write_text("\n".join(b_cells + t_cells) + "\n", encoding="utf-8")
    barcode_groups.write_text(
        "\n".join([*(f"{bc}\tB_cell" for bc in b_cells), *(f"{bc}\tT_cell" for bc in t_cells)])
        + "\n",
        encoding="utf-8",
    )

    bam_path = tmp_path / "sc_atac.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 800}]}
    with pysam.AlignmentFile(bam_path, "wb", header=header) as out:
        for site_idx, (_, pos1, _ref_b, alt_b, _) in enumerate(sites):
            start0 = pos1 - 20
            ref_read = contig_seq[start0 : start0 + 50]
            alt_read = ref_read[:19] + alt_b + ref_read[20:]
            for group_cells, n_ref, n_alt in ((b_cells, 4, 1), (t_cells, 1, 4)):
                for bc_idx, bc in enumerate(group_cells):
                    for k in range(n_ref + n_alt):
                        seq = ref_read if k < n_ref else alt_read
                        rec = pysam.AlignedSegment(out.header)
                        rec.query_name = f"s{site_idx}_{bc}_{bc_idx}_{k}"
                        rec.query_sequence = seq
                        rec.flag = 0
                        rec.reference_id = 0
                        rec.reference_start = start0
                        rec.mapping_quality = 60
                        rec.cigarstring = "50M"
                        rec.query_qualities = pysam.qualitystring_to_array("I" * 50)
                        rec.set_tag("CB", bc)
                        out.write(rec)
    pysam.index(str(bam_path))

    h5ad_path = tmp_path / "allele_counts.h5ad"
    _invoke(
        count_app,
        [
            "count-variants-sc",
            str(bam_path),
            str(vcf_gz),
            str(barcodes_txt),
            "--feature",
            str(peaks_bed),
            "--samples",
            "SAMPLE1",
            "--out_file",
            str(h5ad_path),
        ],
    )
    imbalance_base = tmp_path / "imbalance.tsv"
    _invoke(
        analyze_app,
        [
            "find-imbalance-sc",
            str(h5ad_path),
            str(barcode_groups),
            "--sample",
            "SAMPLE1",
            "--phased",
            "--min",
            "5",
            "--pseudocount",
            "1",
            "--out_file",
            str(imbalance_base),
        ],
    )
    compare_base = tmp_path / "comparison.tsv"
    _invoke(
        analyze_app,
        [
            "compare-imbalance",
            str(h5ad_path),
            str(barcode_groups),
            "--sample",
            "SAMPLE1",
            "--groups",
            "B_cell",
            "--groups",
            "T_cell",
            "--phased",
            "--min",
            "5",
            "--pseudocount",
            "1",
            "--out_file",
            str(compare_base),
        ],
    )
    return h5ad_path, tmp_path / "imbalance_B_cell.tsv", tmp_path / "comparison_B_cell_T_cell.tsv"


def test_doc_single_cell_tutorial_end_to_end(tmp_path: Path) -> None:
    """Execute documented single-cell count, find-imbalance-sc, compare-imbalance, and pandas snippet."""
    h5ad_path, b_cell_tsv, compare_tsv = _run_sc_tutorial_pipeline(tmp_path)

    adata = ad.read_h5ad(h5ad_path)
    assert {"ref", "alt", "other"} <= set(adata.layers)
    assert "samples" in adata.uns and "feature" in adata.uns

    # Exact documented pandas snippet from docs/source/tutorials/single_cell_workflow.rst.
    within = pd.read_csv(b_cell_tsv, sep="\t")
    assert list(within.columns) == [
        "region",
        "num_snps",
        "mu",
        "null_ll",
        "alt_ll",
        "pval",
        "fdr_pval",
    ]
    assert len(within) == 2
    sig_within = within.loc[within["fdr_pval"] < 0.05]
    assert list(sig_within[["region", "mu", "fdr_pval"]].columns) == ["region", "mu", "fdr_pval"]

    diff = pd.read_csv(compare_tsv, sep="\t")
    assert list(diff.columns) == [
        "region",
        "num_snps",
        "combined_mu",
        "mu1",
        "mu2",
        "null_ll",
        "alt_ll",
        "pval",
        "fdr_pval",
    ]
    assert len(diff) == 2
    sig_diff = diff.loc[diff["fdr_pval"] < 0.05]
    assert list(sig_diff[["region", "mu1", "mu2", "fdr_pval"]].columns) == [
        "region",
        "mu1",
        "mu2",
        "fdr_pval",
    ]


def test_doc_single_cell_zarr_parquet_export(tmp_path: Path) -> None:
    """Execute documented Zarr and Parquet export recipe (skipped cleanly if optional extras absent)."""
    pytest.importorskip("pyarrow")
    pytest.importorskip("zarr")

    h5ad_path, b_cell_tsv, _ = _run_sc_tutorial_pipeline(tmp_path)

    # Exact documented export snippet from docs/source/user_guide/single_cell.rst.
    adata = ad.read_h5ad(h5ad_path)
    zarr_out = tmp_path / "allele_counts.zarr"
    var_pq = tmp_path / "allele_counts_variants.parquet"
    feat_pq = tmp_path / "allele_counts_features.parquet"
    res_pq = tmp_path / "ai_results_B_cell.parquet"

    adata.write_zarr(zarr_out)
    adata.var.to_parquet(var_pq)
    if "feature" in adata.uns:
        adata.uns["feature"].to_parquet(feat_pq, index=False)

    results = pd.read_csv(b_cell_tsv, sep="\t")
    results.to_parquet(res_pq, index=False)

    reloaded = ad.read_zarr(zarr_out)
    assert reloaded.shape == adata.shape
    assert len(pd.read_parquet(var_pq)) == len(adata.var)
    assert len(pd.read_parquet(feat_pq)) == len(adata.uns["feature"])
    assert len(pd.read_parquet(res_pq)) == len(results)
