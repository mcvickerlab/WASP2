"""Check the public help and compatibility of existing command lines."""

import re

import pytest
from typer.main import get_command
from typer.testing import CliRunner

from analysis.__main__ import app as analyze
from counting.__main__ import app as count
from mapping.__main__ import app as mapping


@pytest.mark.parametrize("width", [80, 160, 240])
@pytest.mark.parametrize(
    "app,command,required",
    [
        (mapping, "make-reads", "--variants"),
        (mapping, "filter-remapped", "--wasp-data-json"),
        (count, "count-variants", "--background-vcf"),
        (count, "count-variants-sc", "--variants"),
        (count, "count-cohort", "--unit"),
        (analyze, "find-imbalance", "--model"),
        (analyze, "find-imbalance-sc", "--phased"),
        (analyze, "compare-imbalance", "--phased"),
    ],
)
def test_standard_help(app, command, required, width):
    runner = CliRunner(env={"COLUMNS": str(width), "NO_COLOR": "1"})
    result = runner.invoke(app, [command, "--help"], terminal_width=width)
    assert result.exit_code == 0, result.output
    text = re.sub(r"\x1b\[[0-9;]*m", "", result.output)
    assert max(map(len, text.splitlines())) <= width
    assert required in text
    for token in (
        "v7a",
        "expanded-1b",
        "common-support-1a",
        "active_dag",
        "S0-missed",
        "--use-rust",
    ):
        assert token not in text
    if command == "make-reads":
        assert "focal-patch-v2" in text
        assert "Experimental options" not in text
    else:
        assert "focal-patch-v2" not in text
    subcommand = get_command(app).commands[command]
    assert subcommand.help
    flags = set(re.findall(r"(?<![\w-])--[\w-]+", text))
    for param in subcommand.params:
        if getattr(param, "hidden", False):
            continue
        for option in (*param.opts, *param.secondary_opts):
            if option.startswith("--"):
                assert option in flags
        panel = getattr(param, "rich_help_panel", None)
        if panel:
            assert panel in text


@pytest.mark.parametrize(
    "app,command,options",
    [
        (
            mapping,
            "filter-remapped",
            {"--v7a-repeat-completion", "--no-v7a-repeat-completion", "--use-rust", "--no-rust"},
        ),
        (mapping, "make-reads", {"--indels", "--snps-only"}),
        (
            count,
            "count-variants",
            {"--admission-mode", "--use-rust", "--no-rust", "--include-indels"},
        ),
        (count, "count-variants-sc", {"--indels", "--snps-only"}),
    ],
)
def test_compatibility_options_remain_registered(app, command, options):
    params = get_command(app).commands[command].params
    names = {flag for p in params for flag in (*p.opts, *p.secondary_opts)}
    assert options <= names
