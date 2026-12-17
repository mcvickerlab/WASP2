"""Run the same SNV through both public counting modes with fixed fragment evidence."""

import anndata as ad
import pysam
import pytest
from tests.counting.test_context_cli import FOCAL, REF, SEQ, SNV, count, table, vcf, write_bam


@pytest.mark.parametrize("single_cell", [False, True], ids=["bulk", "single-cell"])
@pytest.mark.parametrize(
    "case",
    [
        "neither-end",
        "both-ends",
        "invalid-first",
        "invalid-last",
        "distinct",
        "read-groups",
        "secondary",
        "same-end",
        "mate-conflict",
        "duplicate",
        "same-base",
    ],
)
def test_fragment_identity_matches_across_modes(tmp_path, single_cell, case):
    ref = tmp_path / "ref.fa"
    ref.write_text(">chrT\n" + SEQ.ljust(250, "A") + "\n")
    pysam.faidx(str(ref))
    variants = vcf(tmp_path / "donor.vcf", [SNV, FOCAL])
    cells = tmp_path / "cells"
    cells.write_text("A\n")
    alt = REF[:12] + SNV[2] + REF[13:]
    first = 65 if case in ("mate-conflict", "same-end") else 0
    second = {"secondary": 256, "duplicate": 1024, "same-end": 65, "mate-conflict": 129}.get(
        case, 0
    )
    invalid = {
        "neither-end": (1, 1),
        "both-ends": (193, 193),
        "invalid-first": (1, 65),
        "invalid-last": (65, 1),
    }
    first, second = invalid.get(case, (first, second))
    seed = tmp_path / "seed.bam"
    name = "other" if case == "distinct" else "pair"
    sequence = REF if case in ("secondary", "same-base") or case in invalid else alt
    write_bam(seed, [("pair", "A", REF, "49M", first), (name, "A", sequence, "49M", second)])
    bam = tmp_path / "input.bam"
    with pysam.AlignmentFile(seed) as src:
        header = src.header.to_dict()
        header["RG"] = [{"ID": group, "SM": "D"} for group in ("one", "two")]
        with pysam.AlignmentFile(bam, "wb", header=header) as dest:
            for i, read in enumerate(src):
                read.set_tag("RG", "two" if case == "read-groups" and i else "one")
                if i and case == "secondary":
                    # Same query sequence. Only the alignment shifts under the focal site.
                    read.reference_start += next(j for j in range(1, 13) if REF[12 - j] == SNV[2])
                dest.write(read)
    pysam.index(str(bam))

    def votes(mode):
        out = tmp_path / (mode + (".h5ad" if single_cell else ".tsv"))
        result = count(
            (bam, variants, ref if mode == "joint" else None),
            out,
            "--sample",
            "D",
            mode=mode,
            cells=cells if single_cell else None,
        )
        assert result.exit_code == 0, (result.output, result.exception)
        if single_cell:
            data = ad.read_h5ad(out)
            assert list(data.obs_names) == ["A"]
            site = list(map(int, data.var["pos"])).index(SNV[0])
            return tuple(int(data.layers[k][0, site]) for k in ("ref", "alt"))
        row = next(r for r in table(out) if int(r["pos"]) == SNV[0])
        return int(row["ref_count"]), int(row["alt_count"])

    standalone = votes("snv")
    joint = votes("joint")
    expected = {
        **dict.fromkeys(invalid, (0, 0)),
        "distinct": (1, 1),
        "read-groups": (1, 1),
        "secondary": (1, 0),
        "same-end": (0, 0),
        "mate-conflict": (0, 0),
        "duplicate": (1, 0) if single_cell else (0, 0),
        "same-base": (1, 0),
    }
    assert standalone == joint == expected[case]
