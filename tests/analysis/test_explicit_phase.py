"""An explicit phase request must never silently select an unphased test."""

import re
from types import SimpleNamespace

import pytest
from typer.testing import CliRunner

from analysis.__main__ import app
from analysis.experimental_context_bb import _resolve_effective_phased


@pytest.mark.parametrize("gt,code", [("0|1", 0), ("1|0", 1)])
def test_one_orientation_is_phased(gt, code):
    row = SimpleNamespace(raw_gt=gt, gt_num=code, chrom="chr1", pos=17)
    assert _resolve_effective_phased([row], True)
    assert not _resolve_effective_phased([row], False)


@pytest.mark.parametrize("gt", ["0/1", "1/0", "1|1", "./.", None])
def test_explicit_phase_rejects_incompatible_rows(gt):
    bad = SimpleNamespace(raw_gt=gt, gt_num=None, chrom="chr1", pos=17)
    good = SimpleNamespace(raw_gt="0|1", gt_num=0, chrom="chr1", pos=18)
    for rows in ([bad], [good, bad]):
        with pytest.raises(ValueError, match=r"chr1:17.*--phased requires"):
            _resolve_effective_phased(rows, True)
        assert not _resolve_effective_phased(rows, False)


@pytest.mark.parametrize("per_donor", [True, False])
def test_explicit_phase_cli_reports_invalid_genotypes(tmp_path, per_donor):
    data = tmp_path / "input.tsv"
    data.write_text(
        "donor_id\tchrom\tpos\tref\talt\tref_count\talt_count\tGT\tregion\n"
        "D\t1\t101\tA\tG\t20\t1\t0/1\tR\n"
        "D\t1\t102\tA\tG\t13\t3\t0/1\tR\n"
    )
    out = tmp_path / "result.tsv"
    args = ["find-imbalance", str(data), "--phased", "--region-col", "region", "-o", str(out)]
    if per_donor:
        args += ["--scope", "per-donor", "--unit", "feature", "--min-donor-observations", "1"]
    runner = CliRunner(env={"COLUMNS": "240", "NO_COLOR": "1"})
    result = runner.invoke(app, args)
    output = re.sub(r"\x1b\[[0-9;]*m", "", result.output)
    assert result.exit_code == 2, output
    assert "--phased" in output and "0|1" in output
    assert not out.exists()
