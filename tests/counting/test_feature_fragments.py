"""Trace fragment counts from a joint H5AD through both grouped tests."""

import anndata as ad
import pytest
from tests.counting.test_context_cli import FOCAL, REF, SEQ, count, vcf, write_bam

from analysis.as_analysis_sc import get_imbalance_sc
from analysis.compare_ai import get_compared_imbalance
from analysis.run_analysis_sc import process_adata_inputs


@pytest.mark.parametrize("pseudocount", [0, 1])
def test_one_fragment_per_cell_per_feature(tmp_path, pseudocount):
    import pysam

    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chrT\n" + SEQ.ljust(250, "A") + "\n")
    pysam.faidx(str(fasta))
    variants = vcf(
        tmp_path / "donor.vcf",
        [(95, SEQ[94], "C", "0|1"), (98, SEQ[97], "T", "0|1"), FOCAL],
    )
    bam = tmp_path / "reads.bam"
    write_bam(bam, [("same", cell, REF, "49M", 0) for cell in ("A", "B")])
    bed = tmp_path / "peaks.bed"
    bed.write_text("chrT\t80\t129\nchrT\t96\t129\n")
    cells = tmp_path / "cells"
    cells.write_text("A\nB\n")
    groups = tmp_path / "groups.tsv"
    groups.write_text("A\tx\nB\ty\n")
    out = tmp_path / "matrix.h5ad"
    result = count((bam, variants, fasta), out, "--feature", bed, mode="joint", cells=cells)
    assert result.exit_code == 0, (result.output, result.exception)
    matrix = ad.read_h5ad(out)
    assert matrix.layers["ref"].toarray().tolist() == [[1, 1, 1]] * 2
    selected = process_adata_inputs(matrix, bc_map=groups)
    assert selected.phased
    for analyze in (get_imbalance_sc, get_compared_imbalance):
        args = {"phased": True, "sample": "D", "pseudocount": pseudocount}
        results = analyze(selected.adata, min_count=1, **args)
        assert len(results) == (2 if analyze is get_imbalance_sc else 1)
        for frame in results.values():
            assert set(frame.region) == {"chrT_80_129", "chrT_96_129"}
        assert not analyze(selected.adata, min_count=2, **args)


def test_shared_site_does_not_multiply_across_overlapping_features():
    import pandas as pd
    from scipy.sparse import csr_matrix

    ref = csr_matrix([[1], [1]])
    counts = ad.AnnData(
        X=ref,
        obs=pd.DataFrame({"group": ["x", "y"]}, index=["A", "B"]),
        var=pd.DataFrame({"index": [0]}, index=["snv"]),
        layers={"ref": ref, "alt": csr_matrix(ref.shape)},
        uns={"feature": pd.DataFrame({"region": ["R", "S"], "index": [0, 0]})},
    )
    assert not get_compared_imbalance(counts, min_count=2)
    tested = get_compared_imbalance(counts, min_count=1)[("x", "y")]
    assert tested.set_index("region")["num_snps"].to_dict() == {"R": 1, "S": 1}
