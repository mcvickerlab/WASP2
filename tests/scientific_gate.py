"""Run the focused Python suite with an installed default wheel, dev and plink extras.

Activate the environment and run python -m tests.scientific_gate from the
repository root. The companion native suite runs with cargo test --locked
--manifest-path rust/Cargo.toml --test scientific_mapping.
"""

import os
import xml.etree.ElementTree as ET
from pathlib import Path
from tempfile import TemporaryDirectory

import pytest
import wasp2_rust.wasp2_rust as native

import analysis
import counting
import mapping

SELECTION = [
    "tests/test_cli_pairwise.py",
    "tests/test_public_compatibility.py",
    "tests/test_scientific_properties.py",
    "tests/mapping/test_multisample_phase.py",
    "tests/mapping/test_mapping_phase_cli.py",
    "tests/mapping/test_single_sample_snv_phase.py",
    "tests/counting/test_snv_mates.py",
    "tests/counting/test_feature_fragments.py",
    "tests/counting/test_context_cli.py",
    "tests/counting/test_context_indels.py",
    "tests/test_rust_python_counting_parity.py::test_archived_snp_priority",
    "tests/analysis/test_explicit_phase.py",
    "tests/analysis/test_inference_invariants.py",
    "tests/analysis/test_scipy_numerical_kernel.py::test_many_high_depth_unphased_observations_remain_finite",
    "tests/analysis/test_donor_local_statistics.py::test_allele_swap_preserves_tests_and_mirrors_single_snp_mu",
    "tests/analysis/test_centered_arithmetic.py::test_balanced_centered_bulk",
    "tests/test_doc_cli_parity.py",
    "tests/test_public_api_contract.py",
    "tests/test_doc_examples_exec.py::test_doc_bulk_snv_and_pandas_postproc",
    "tests/test_doc_examples_exec.py::test_doc_cohort_and_per_donor_workflow",
    "tests/test_doc_examples_exec.py::test_doc_bulk_joint_snv_indel_workflow",
    "tests/test_doc_examples_exec.py::test_doc_single_cell_tutorial_end_to_end",
]


class GateSelection:
    deselected = 0

    def pytest_deselected(self, items):
        self.deselected += len(items)


def main():
    prefix = Path(os.environ["VIRTUAL_ENV"]).resolve()
    for module in (analysis, counting, mapping, native):
        path = Path(module.__file__).resolve()
        if not path.is_relative_to(prefix):
            raise SystemExit(f"Expected installed module under {prefix}, found {path}")
        print(path)
    if not getattr(native, "RESEARCH_LINEAR", False) or not native.research_linear_enabled():
        raise SystemExit(
            "Use the default wheel with bounded linear fitting for the scientific gate"
        )
    with TemporaryDirectory() as root:
        xml = Path(root) / "result.xml"
        selection = GateSelection()
        result = pytest.main(
            [
                "-q",
                "-o",
                "junit_family=xunit1",
                "--hypothesis-show-statistics",
                f"--junitxml={xml}",
                *SELECTION,
            ],
            plugins=[selection],
        )
        if result:
            raise SystemExit(result)
        if selection.deselected:
            raise SystemExit(f"The scientific gate deselected {selection.deselected} tests")
        cases = ET.parse(xml).findall(".//testcase")
        if not cases or any(case.find("skipped") is not None for case in cases):
            raise SystemExit("The scientific gate requires a nonempty run without skips")


if __name__ == "__main__":
    main()
