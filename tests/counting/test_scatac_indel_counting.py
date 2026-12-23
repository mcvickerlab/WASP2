"""End-to-end scATAC indel + joint counting and downstream differential AI tests."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import anndata as ad
import pysam
import pytest
from typer.testing import CliRunner

from analysis.__main__ import app as analysis_app
from counting.__main__ import app as count_app
from wasp2.combinatorics_indels import (
    run_combinatorics_filter_remapped,
    run_combinatorics_make_reads,
)


def _rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def _make_seq(length: int, seed: int = 42) -> str:
    bases = "ACGT"
    out: list[str] = []
    x = seed
    for i in range(length):
        x = (1103515245 * x + 12345 + i * 29) & 0x7FFFFFFF
        b = bases[(x >> 16) & 3]
        if len(out) >= 2 and out[-1] == b and out[-2] == b:
            b = bases[((x >> 16) + 1) & 3]
        out.append(b)
    return "".join(out)


def _find_bwa() -> str | None:
    for cand in (
        shutil.which("bwa"),
        "/opt/homebrew/bin/bwa",
    ):
        if cand and Path(cand).is_file():
            return cand
    return None


def test_scatac_joint_and_indel_e2e_cb_preserved_and_pcr_dups_filtered(tmp_path: Path) -> None:
    bwa_exe = _find_bwa()
    if bwa_exe is None:
        pytest.skip("bwa binary not available on PATH")

    base = _make_seq(6000, seed=303)
    snv_pos0 = 1500
    indel_pos0 = 3500
    snv_ref = base[snv_pos0]
    snv_alt = "G" if snv_ref != "G" else "C"
    ind_ref = "ACGTACGT"
    ind_alt = "A"

    ref_seq = (
        base[:snv_pos0]
        + snv_ref
        + base[snv_pos0 + 1 : indel_pos0]
        + ind_ref
        + base[indel_pos0 + len(ind_ref) :]
    )
    alt_hap = (
        base[:snv_pos0]
        + snv_alt
        + base[snv_pos0 + 1 : indel_pos0]
        + ind_alt
        + base[indel_pos0 + len(ind_ref) :]
    )

    ref_fa = tmp_path / "ref.fa"
    ref_fa.write_text(f">chr1\n{ref_seq}\n", encoding="ascii")
    pysam.faidx(str(ref_fa))
    subprocess.run([bwa_exe, "index", str(ref_fa)], check=True, capture_output=True)

    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=6000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
        f"chr1\t{snv_pos0 + 1}\t.\t{snv_ref}\t{snv_alt}\t100\tPASS\t.\tGT\t0|1\n"
        f"chr1\t{indel_pos0 + 1}\t.\t{ind_ref}\t{ind_alt}\t100\tPASS\t.\tGT\t0|1\n",
        encoding="ascii",
    )
    peaks = tmp_path / "peaks.bed"
    peaks.write_text(
        f"chr1\t{snv_pos0 - 200}\t{snv_pos0 + 200}\tpeak_snv\n"
        f"chr1\t{indel_pos0 - 200}\t{indel_pos0 + 200}\tpeak_indel\n",
        encoding="ascii",
    )

    barcodes = ["CELLA-1", "CELLB-1", "CELLC-1", "CELLD-1"]
    barcodes_file = tmp_path / "barcodes.tsv"
    barcodes_file.write_text("\n".join(barcodes) + "\n", encoding="ascii")
    groups_file = tmp_path / "groups.tsv"
    groups_file.write_text(
        "CELLA-1\tPopA\nCELLB-1\tPopA\nCELLC-1\tPopB\nCELLD-1\tPopB\n",
        encoding="ascii",
    )

    fq1 = tmp_path / "r1.fq"
    fq2 = tmp_path / "r2.fq"
    read_cb: dict[str, str] = {}
    dup_qnames: set[str] = set()
    read_len = 100
    frag_len = 150  # overlapping mates to verify 0 double-counting!

    with fq1.open("w", encoding="ascii") as w1, fq2.open("w", encoding="ascii") as w2:
        # PopA cells: REF-biased at indel (6 REF, 1 ALT each), balanced at SNV (3 REF, 3 ALT)
        # PopB cells: ALT-biased at indel (1 REF, 6 ALT each), balanced at SNV (3 REF, 3 ALT)
        for ci, cb in enumerate(barcodes):
            is_pop_a = ci < 2
            n_ind_ref, n_ind_alt = (6, 1) if is_pop_a else (1, 6)
            for k in range(n_ind_ref):
                qn = f"ind_ref_{ci}_{k}"
                s = indel_pos0 - 50 - k
                frag = ref_seq[s : s + frag_len]
                r1, r2 = frag[:read_len], _rc(frag[-read_len:])
                w1.write(f"@{qn}\n{r1}\n+\n{'I' * read_len}\n")
                w2.write(f"@{qn}\n{r2}\n+\n{'I' * read_len}\n")
                read_cb[qn] = cb
            for k in range(n_ind_alt):
                qn = f"ind_alt_{ci}_{k}"
                s = indel_pos0 - 50 - k
                frag = alt_hap[s : s + frag_len]
                r1, r2 = frag[:read_len], _rc(frag[-read_len:])
                w1.write(f"@{qn}\n{r1}\n+\n{'I' * read_len}\n")
                w2.write(f"@{qn}\n{r2}\n+\n{'I' * read_len}\n")
                read_cb[qn] = cb
            # Inject 1 explicit PCR duplicate per cell on the indel locus (flag 0x400)
            dup_qn = f"ind_dup_{ci}"
            s = indel_pos0 - 45
            frag = ref_seq[s : s + frag_len]
            r1, r2 = frag[:read_len], _rc(frag[-read_len:])
            w1.write(f"@{dup_qn}\n{r1}\n+\n{'I' * read_len}\n")
            w2.write(f"@{dup_qn}\n{r2}\n+\n{'I' * read_len}\n")
            read_cb[dup_qn] = cb
            dup_qnames.add(dup_qn)

            for k in range(3):
                for lbl, hap in (("ref", ref_seq), ("alt", alt_hap)):
                    qn = f"snv_{lbl}_{ci}_{k}"
                    s = snv_pos0 - 50 - k
                    frag = hap[s : s + frag_len]
                    r1, r2 = frag[:read_len], _rc(frag[-read_len:])
                    w1.write(f"@{qn}\n{r1}\n+\n{'I' * read_len}\n")
                    w2.write(f"@{qn}\n{r2}\n+\n{'I' * read_len}\n")
                    read_cb[qn] = cb

    orig_sam = tmp_path / "orig.sam"
    with orig_sam.open("wb") as os_h:
        subprocess.run(
            [bwa_exe, "mem", "-M", "-I", "150,20", str(ref_fa), str(fq1), str(fq2)],
            stdout=os_h,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    tagged_bam = tmp_path / "orig_tagged.bam"
    with (
        pysam.AlignmentFile(str(orig_sam), "r") as r_in,
        pysam.AlignmentFile(str(tagged_bam), "wb", header=r_in.header) as w_out,
    ):
        for rec in r_in.fetch(until_eof=True):
            qn = rec.query_name or ""
            if qn in read_cb:
                rec.set_tag("CB", read_cb[qn], value_type="Z")
                rec.set_tag("UB", f"UMI_{qn}", value_type="Z")
            if qn in dup_qnames:
                rec.flag |= 0x400
            w_out.write(rec)
    orig_bam = tmp_path / "orig.bam"
    pysam.sort("-o", str(orig_bam), str(tagged_bam))
    pysam.index(str(orig_bam))

    out_dir = tmp_path / "map_out"
    bundle = run_combinatorics_make_reads(
        bam_file=str(orig_bam),
        variant_file=str(vcf),
        reference=str(ref_fa),
        variants_mode="joint",
        samples=["S1"],
        out_dir=str(out_dir),
        fastq_r1=str(fq1),
        fastq_r2=str(fq2),
        threads=2,
    )
    rem_sam = tmp_path / "remap.sam"
    with rem_sam.open("wb") as os_h:
        subprocess.run(
            [
                bwa_exe,
                "mem",
                "-M",
                "-I",
                "150,20",
                "-h",
                "64,64",
                "-L",
                "5,5",
                str(ref_fa),
                str(bundle["remap_fq1"]),
                str(bundle["remap_fq2"]),
            ],
            stdout=os_h,
            stderr=subprocess.DEVNULL,
            check=True,
        )
    rem_bam = tmp_path / "remap.bam"
    pysam.sort("-o", str(rem_bam), str(rem_sam))

    filt_bam = out_dir / "sc_wasp_filt.bam"
    json_path = out_dir / f"{orig_bam.stem}_wasp_data_files.json"
    run_combinatorics_filter_remapped(
        remapped_bam=str(rem_bam),
        wasp_data_json=str(json_path),
        wasp_out_bam=str(filt_bam),
        threads=2,
    )

    # Verify CB and UB tags preserved on WI/WA-certified indel records
    cb_seen = 0
    ub_seen = 0
    with pysam.AlignmentFile(str(filt_bam), "rb") as bf:
        for rec in bf.fetch(until_eof=True):
            if rec.has_tag("WI"):
                assert rec.has_tag("CB")
                assert rec.has_tag("UB")
                cb_seen += 1
                ub_seen += 1
    assert cb_seen > 0 and ub_seen == cb_seen

    runner = CliRunner()
    joint_h5ad = tmp_path / "sc_joint.h5ad"
    res_joint = runner.invoke(
        count_app,
        [
            "count-variants-sc",
            str(filt_bam),
            str(vcf),
            str(barcodes_file),
            "--samples",
            "S1",
            "--feature",
            str(peaks),
            "--variants",
            "joint",
            "-o",
            str(joint_h5ad),
        ],
    )
    assert res_joint.exit_code == 0, res_joint.output
    adata = ad.read_h5ad(joint_h5ad)
    assert adata.shape == (4, 2)

    snv_id = f"chr1:{snv_pos0 + 1}:{snv_ref}>{snv_alt}"
    ind_id = f"chr1:{indel_pos0 + 1}:{ind_ref}>{ind_alt}"
    assert snv_id in set(adata.var_names)
    assert ind_id in set(adata.var_names)

    # Exact per-cell counts at indel: PCR duplicate (0x400) excluded & overlapping mates counted ONCE
    ind_col = list(adata.var_names).index(ind_id)
    ref_vec = adata.layers["ref"].toarray()[:, ind_col].tolist()
    alt_vec = adata.layers["alt"].toarray()[:, ind_col].tolist()
    assert ref_vec == [6, 6, 1, 1], f"Unexpected per-cell indel ref counts: {ref_vec}"
    assert alt_vec == [1, 1, 6, 6], f"Unexpected per-cell indel alt counts: {alt_vec}"

    # Verify --variants indel restricts to indel variant only
    indel_h5ad = tmp_path / "sc_indel_only.h5ad"
    res_indel = runner.invoke(
        count_app,
        [
            "count-variants-sc",
            str(filt_bam),
            str(vcf),
            str(barcodes_file),
            "--samples",
            "S1",
            "--feature",
            str(peaks),
            "--variants",
            "indel",
            "-o",
            str(indel_h5ad),
        ],
    )
    assert res_indel.exit_code == 0, res_indel.output
    adata_ind = ad.read_h5ad(indel_h5ad)
    assert list(adata_ind.var_names) == [ind_id]

    # Verify downstream find-imbalance-sc and compare-imbalance run cleanly on joint .h5ad
    res_fi = runner.invoke(
        analysis_app,
        [
            "find-imbalance-sc",
            str(joint_h5ad),
            str(groups_file),
            "--min_count",
            "2",
            "-o",
            str(tmp_path / "fi.tsv"),
        ],
    )
    assert res_fi.exit_code == 0, res_fi.output

    res_ci = runner.invoke(
        analysis_app,
        [
            "compare-imbalance",
            str(joint_h5ad),
            str(groups_file),
            "--min_count",
            "2",
            "-o",
            str(tmp_path / "ci.tsv"),
        ],
    )
    assert res_ci.exit_code == 0, res_ci.output
