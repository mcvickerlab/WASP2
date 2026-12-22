"""Parity tests between live WASP2 Typer/Click CLIs and README / Sphinx documentation."""

from __future__ import annotations

import enum
import inspect
import re
import shlex
from pathlib import Path
from typing import Any

from typer.main import get_command
from typer.testing import CliRunner

from analysis.__main__ import app as analyze_app
from counting.__main__ import app as count_app
from mapping.__main__ import app as map_app
from mapping.run_mapping import run_make_remap_reads

REPO_ROOT = Path(__file__).resolve().parents[1]
README_PATH = REPO_ROOT / "README.md"
DOCS_SOURCE = REPO_ROOT / "docs" / "source"
USER_GUIDES_DIR = DOCS_SOURCE / "user_guide"
TUTORIALS_DIR = DOCS_SOURCE / "tutorials"

CLI_APPS = {
    "wasp2-map": map_app,
    "wasp2-count": count_app,
    "wasp2-analyze": analyze_app,
}

EXPECTED_SUBCOMMANDS = {
    "wasp2-map": {"make-reads", "filter-remapped"},
    "wasp2-count": {"count-variants", "count-cohort", "count-variants-sc"},
    "wasp2-analyze": {"find-imbalance", "find-imbalance-sc", "compare-imbalance"},
}

# Explicit non-WASP2 CLI flags appearing in README/User Guide prose or wrapper commands.
NON_WASP2_FLAG_ALLOWLIST: dict[str, set[str]] = {
    "README.md": {
        "--bind",  # apptainer/singularity exec
        "--force-reinstall",  # pip install
        "--no-deps",  # pip install
        "--rm",  # docker run
        "--strict-channel-priority",  # mamba install
    },
    "docs/source/user_guide/counting.rst": {
        "--barcode_map",  # explicit negative note: "not ``--barcode_map``"
    },
}

_ANSI_RE = re.compile(r"\x1b\[[0-9;]*m")
_SHELL_STOP_TOKENS = {"|", ";", "&&", "||", ">", ">>", "<", "2>&1"}


def _strip_ansi(text: str) -> str:
    return _ANSI_RE.sub("", text)


def _live_registry() -> dict[str, dict[str, Any]]:
    return {cli: dict(get_command(app).commands) for cli, app in CLI_APPS.items()}


def _option_flags(param: Any) -> list[str]:
    return [opt for opt in (*param.opts, *param.secondary_opts) if opt.startswith("-")]


def _extract_bash_blocks(path: Path) -> list[str]:
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".md":
        return re.findall(r"```bash\n(.*?)```", text, re.DOTALL)

    blocks: list[str] = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        if re.match(r"^\s*\.\.\s+code-block::\s*(?:bash|sh|shell)\s*$", lines[i]):
            i += 1
            while i < len(lines) and (not lines[i].strip() or lines[i].lstrip().startswith(":")):
                i += 1
            if i < len(lines):
                indent = len(lines[i]) - len(lines[i].lstrip())
                block_lines: list[str] = []
                while i < len(lines):
                    ln = lines[i]
                    if not ln.strip():
                        block_lines.append("")
                        i += 1
                    elif (len(ln) - len(ln.lstrip())) >= indent:
                        block_lines.append(ln[indent:])
                        i += 1
                    else:
                        break
                blocks.append("\n".join(block_lines))
        else:
            i += 1
    return blocks


def _extract_wasp2_invocations(doc_paths: list[Path]) -> list[tuple[str, str, list[str]]]:
    invocations: list[tuple[str, str, list[str]]] = []
    for path in doc_paths:
        rel = str(path.relative_to(REPO_ROOT))
        for blk in _extract_bash_blocks(path):
            joined = re.sub(r"\\\n\s*", " ", blk)
            for raw_line in joined.splitlines():
                line = raw_line.strip()
                if not line or line.startswith("#"):
                    continue
                match = re.search(r"\b(wasp2-(?:map|count|analyze))\b(.*)", line)
                if not match:
                    continue
                cli = match.group(1)
                rest = match.group(2)
                tokens = shlex.split(rest, comments=True)
                cmd_tokens: list[str] = []
                for tok in tokens:
                    if tok in _SHELL_STOP_TOKENS:
                        break
                    cmd_tokens.append(tok)
                invocations.append((rel, cli, cmd_tokens))
    return invocations


def test_registered_subcommands_and_help_render_under_force_color() -> None:
    """All 8 expected subcommands exist and render help cleanly even with FORCE_COLOR=1."""
    registry = _live_registry()
    assert {cli: set(subs) for cli, subs in registry.items()} == EXPECTED_SUBCOMMANDS

    runner = CliRunner(env={"FORCE_COLOR": "1", "COLUMNS": "160"})
    for cli, app in CLI_APPS.items():
        res = runner.invoke(app, ["--help"])
        assert res.exit_code == 0, res.output
        clean = _strip_ansi(res.output)
        for sub in EXPECTED_SUBCOMMANDS[cli]:
            assert sub in clean, f"Missing subcommand {sub!r} in `{cli} --help`"


def test_doc_bash_invocations_use_live_subcommands_and_flags() -> None:
    """Every wasp2-* bash invocation in README.md and docs/source/**/*.rst uses live commands/flags."""
    registry = _live_registry()
    doc_paths = [README_PATH, *sorted(DOCS_SOURCE.rglob("*.rst"))]
    invocations = _extract_wasp2_invocations(doc_paths)
    assert len(invocations) >= 60, (
        f"Expected >= 60 documented invocations, found {len(invocations)}"
    )

    errors: list[str] = []
    for rel, cli, tokens in invocations:
        if not tokens or tokens[0] in ("--help", "-h", "--version"):
            continue
        subcmd = tokens[0]
        if subcmd not in registry[cli]:
            errors.append(f"{rel}: unknown subcommand `{cli} {subcmd}`")
            continue
        valid_flags = {"--help", "-h"}
        for param in registry[cli][subcmd].params:
            valid_flags.update(_option_flags(param))
        for tok in tokens[1:]:
            if tok.startswith("-") and tok != "-":
                flag = tok.split("=", 1)[0]
                if flag not in valid_flags:
                    errors.append(f"{rel}: unknown flag `{flag}` for `{cli} {subcmd}`")

    assert not errors, "Invalid documented CLI invocations:\n  " + "\n  ".join(errors)


def test_all_public_cli_option_groups_are_documented() -> None:
    """Every non-hidden public CLI option group across all 8 subcommands appears in docs."""
    registry = _live_registry()
    all_docs_text = "\n".join(
        p.read_text(encoding="utf-8") for p in [README_PATH, *sorted(DOCS_SOURCE.rglob("*.rst"))]
    )

    undocumented: list[str] = []
    for cli, subcmds in registry.items():
        for sub_name, sub_cmd in subcmds.items():
            for param in sub_cmd.params:
                if getattr(param, "hidden", False):
                    continue
                long_flags = [o for o in _option_flags(param) if o.startswith("--")]
                if long_flags and not any(flag in all_docs_text for flag in long_flags):
                    undocumented.append(f"{cli} {sub_name}: {long_flags}")

    assert not undocumented, "Undocumented public CLI option groups:\n  " + "\n  ".join(
        undocumented
    )


def test_inline_prose_flags_match_live_cli_registry() -> None:
    """Every inline --flag token in README, User Guides, and Tutorials exists on a live CLI."""
    registry = _live_registry()
    all_live_flags = {"--help", "--version"}
    for subcmds in registry.values():
        for sub_cmd in subcmds.values():
            for param in sub_cmd.params:
                all_live_flags.update(_option_flags(param))

    target_docs = [
        README_PATH,
        *sorted(USER_GUIDES_DIR.glob("*.rst")),
        *sorted(TUTORIALS_DIR.glob("*.rst")),
    ]
    unknown_by_file: dict[str, list[str]] = {}
    for path in target_docs:
        rel = str(path.relative_to(REPO_ROOT))
        allow = NON_WASP2_FLAG_ALLOWLIST.get(rel, set())
        tokens = set(re.findall(r"(?<![\w-])--[a-zA-Z][a-zA-Z0-9_-]*", path.read_text("utf-8")))
        unknown = sorted(tokens - all_live_flags - allow)
        if unknown:
            unknown_by_file[rel] = unknown

    assert not unknown_by_file, f"Unknown inline --flag tokens in docs: {unknown_by_file}"


def _extract_default_clause(guide_text: str, section_marker: str, flag: str) -> str:
    """Return the `(default: ...)` clause for `flag` within the section starting at `section_marker`."""
    idx = guide_text.find(section_marker)
    assert idx != -1, f"Section marker {section_marker!r} not found"
    section = guide_text[idx:]
    bullets = re.findall(r"(?m)^\* .+(?:\n  .+)*", section)
    for bullet in bullets:
        flat = re.sub(r"\s+", " ", bullet)
        pos = flat.find(flag)
        if pos != -1:
            tail = flat[pos + len(flag) :]
            m = re.search(r"\((?:[^)]*?)default:?\s*([^)]+)\)", tail, re.IGNORECASE)
            if m:
                return m.group(1)
    raise AssertionError(
        f"No bullet with `(default: ...)` found for {flag!r} under {section_marker!r}"
    )


def test_user_guide_documented_defaults_match_live_defaults() -> None:
    """Every (default: ...) statement in docs/source/user_guide/*.rst matches live defaults."""
    from wasp2.combinatorics_indels import DEFAULT_INDEL_INSERT_QUAL, DEFAULT_MAX_INDEL_LEN

    registry = _live_registry()
    guides = {p.name: p.read_text(encoding="utf-8") for p in USER_GUIDES_DIR.glob("*.rst")}

    def _find_param(cli: str, sub: str, flag: str) -> Any:
        for p in registry[cli][sub].params:
            if flag in _option_flags(p):
                return p
        raise AssertionError(f"Option {flag!r} not found on `{cli} {sub}`")

    def _live_default_token(cli: str, sub: str, flag: str) -> str:
        val = _find_param(cli, sub, flag).default
        if isinstance(val, enum.Enum):
            return str(val.value)
        if isinstance(val, bool):
            return flag if val else "disabled"
        if val is None:
            return "None"
        return str(val)

    # 1. Verify direct Click/Typer defaults bidirectionally against User Guide `(default: ...)` text.
    click_default_checks: list[tuple[str, str, str, str, str]] = [
        ("mapping.rst", "``make-reads``", "wasp2-map", "make-reads", "--variants"),
        ("mapping.rst", "``make-reads``", "wasp2-map", "make-reads", "--indel-capture-supplement"),
        ("mapping.rst", "``make-reads``", "wasp2-map", "make-reads", "--biallelic-only"),
        ("mapping.rst", "``make-reads``", "wasp2-map", "make-reads", "--max-seqs"),
        ("mapping.rst", "``make-reads``", "wasp2-map", "make-reads", "--threads"),
        ("mapping.rst", "``make-reads``", "wasp2-map", "make-reads", "--indel-constructor"),
        ("mapping.rst", "``make-reads``", "wasp2-map", "make-reads", "--indel-background-policy"),
        ("mapping.rst", "``filter-remapped``", "wasp2-map", "filter-remapped", "--threads"),
        ("mapping.rst", "``filter-remapped``", "wasp2-map", "filter-remapped", "--same-locus-slop"),
        (
            "mapping.rst",
            "``filter-remapped``",
            "wasp2-map",
            "filter-remapped",
            "--emit-haplotype-inferred",
        ),
        (
            "mapping.rst",
            "``filter-remapped``",
            "wasp2-map",
            "filter-remapped",
            "--complete-repeat-searches",
        ),
        (
            "counting.rst",
            "Command Options for ``count-variants``",
            "wasp2-count",
            "count-variants",
            "--variants",
        ),
        (
            "counting.rst",
            "Command Options for ``count-variants``",
            "wasp2-count",
            "count-variants",
            "--dedup-scope",
        ),
        (
            "counting.rst",
            "Command Options for ``count-variants``",
            "wasp2-count",
            "count-variants",
            "--emit-haplotype-inferred",
        ),
        (
            "counting.rst",
            "Options for ``count-cohort``",
            "wasp2-count",
            "count-cohort",
            "--use-region-names",
        ),
        (
            "counting.rst",
            "Single-Cell ATAC Counting",
            "wasp2-count",
            "count-variants-sc",
            "--variants",
        ),
        (
            "counting.rst",
            "Single-Cell ATAC Counting",
            "wasp2-count",
            "count-variants-sc",
            "--max-indel-len",
        ),
        (
            "analysis.rst",
            "Standard Options for ``find-imbalance``",
            "wasp2-analyze",
            "find-imbalance",
            "--numeric-policy",
        ),
        (
            "analysis.rst",
            "Donor-Local Bulk Analysis",
            "wasp2-analyze",
            "find-imbalance",
            "--dispersion-scope",
        ),
        (
            "analysis.rst",
            "Donor-Local Bulk Analysis",
            "wasp2-analyze",
            "find-imbalance",
            "--min-donor-observations",
        ),
        (
            "analysis.rst",
            "Single-Cell Analysis",
            "wasp2-analyze",
            "find-imbalance-sc",
            "--z_cutoff",
        ),
        (
            "analysis.rst",
            "Single-Cell Analysis",
            "wasp2-analyze",
            "compare-imbalance",
            "--numeric-policy",
        ),
        (
            "single_cell.rst",
            "Step 1: Count Alleles per Cell",
            "wasp2-count",
            "count-variants-sc",
            "--variants",
        ),
        (
            "single_cell.rst",
            "Step 1: Count Alleles per Cell",
            "wasp2-count",
            "count-variants-sc",
            "--max-indel-len",
        ),
        (
            "single_cell.rst",
            "Comparative Imbalance Between Cell Groups",
            "wasp2-analyze",
            "compare-imbalance",
            "--z_cutoff",
        ),
        (
            "single_cell.rst",
            "Comparative Imbalance Between Cell Groups",
            "wasp2-analyze",
            "compare-imbalance",
            "--numeric-policy",
        ),
    ]
    for guide, section, cli, sub, flag in click_default_checks:
        clause = _extract_default_clause(guides[guide], section, flag)
        expected_tok = _live_default_token(cli, sub, flag)
        assert expected_tok in clause, (
            f"Documented default drift for `{cli} {sub} {flag}` in {guide}: "
            f"expected {expected_tok!r} inside {clause!r}"
        )

    # 2. Verify runtime-resolved defaults (where Click default is None) against docs + live constants/help.
    insert_qual_clause = _extract_default_clause(
        guides["mapping.rst"], "``make-reads``", "--insert-qual"
    )
    assert str(DEFAULT_INDEL_INSERT_QUAL) in insert_qual_clause
    assert (
        str(inspect.signature(run_make_remap_reads).parameters["insert_qual"].default)
        in insert_qual_clause
    )
    assert str(DEFAULT_MAX_INDEL_LEN) in _extract_default_clause(
        guides["mapping.rst"], "``make-reads``", "--max-indel-len"
    )
    assert str(DEFAULT_MAX_INDEL_LEN) in _extract_default_clause(
        guides["counting.rst"], "Command Options for ``count-variants``", "--max-indel-len"
    )

    runtime_help_defaults = [
        (
            "counting.rst",
            "Command Options for ``count-variants``",
            "wasp2-count",
            "count-variants",
            "--out_file",
            "counts.tsv",
        ),
        (
            "single_cell.rst",
            "Step 1: Count Alleles per Cell",
            "wasp2-count",
            "count-variants-sc",
            "--out_file",
            "allele_counts.h5ad",
        ),
        (
            "analysis.rst",
            "Standard Options for ``find-imbalance``",
            "wasp2-analyze",
            "find-imbalance",
            "--out_file",
            "ai_results.tsv",
        ),
        (
            "analysis.rst",
            "Standard Options for ``find-imbalance``",
            "wasp2-analyze",
            "find-imbalance",
            "--model",
            "single",
        ),
        (
            "analysis.rst",
            "Standard Options for ``find-imbalance``",
            "wasp2-analyze",
            "find-imbalance",
            "--min",
            "10",
        ),
        (
            "analysis.rst",
            "Standard Options for ``find-imbalance``",
            "wasp2-analyze",
            "find-imbalance",
            "--pseudocount",
            "1",
        ),
        (
            "single_cell.rst",
            "Comparative Imbalance Between Cell Groups",
            "wasp2-analyze",
            "compare-imbalance",
            "--out_file",
            "ai_results_[GROUP1]_[GROUP2].tsv",
        ),
        (
            "single_cell.rst",
            "Comparative Imbalance Between Cell Groups",
            "wasp2-analyze",
            "compare-imbalance",
            "--min",
            "10",
        ),
        (
            "single_cell.rst",
            "Comparative Imbalance Between Cell Groups",
            "wasp2-analyze",
            "compare-imbalance",
            "--pseudocount",
            "1",
        ),
    ]
    for guide, section, cli, sub, flag, expected_token in runtime_help_defaults:
        clause = _extract_default_clause(guides[guide], section, flag)
        assert expected_token in clause, (
            f"Runtime default {expected_token!r} for `{cli} {sub} {flag}` missing in {guide}: {clause!r}"
        )
        help_text = _strip_ansi(_find_param(cli, sub, flag).help or "")
        assert expected_token in help_text, (
            f"Runtime default {expected_token!r} for `{cli} {sub} {flag}` missing in live help: "
            f"{help_text!r}"
        )
