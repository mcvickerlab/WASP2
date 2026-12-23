"""Contract tests guarding Rust .pyi stubs, Sphinx API automodules, and Python API signatures."""

from __future__ import annotations

import ast
import importlib
import inspect
import json
import re
from pathlib import Path
from typing import Any

import wasp2_rust.wasp2_rust as native

REPO_ROOT = Path(__file__).resolve().parents[1]
STUB_PATH = REPO_ROOT / "src" / "wasp2_rust" / "__init__.pyi"
API_DOCS_DIR = REPO_ROOT / "docs" / "source" / "api"
CONTRACT_PATH = REPO_ROOT / "tests" / "contracts" / "public_api_signatures.json"

_ELLIPSIS_SENTINEL = object()
_NO_DEFAULT = object()


def _eval_ast_default(node: ast.expr) -> Any:
    """Evaluate a literal default expression from a .pyi stub AST node."""
    if isinstance(node, ast.Constant):
        if node.value is Ellipsis:
            return _ELLIPSIS_SENTINEL
        return node.value
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        val = _eval_ast_default(node.operand)
        return +val if isinstance(node.op, ast.UAdd) else -val
    raise AssertionError(f"Unsupported default AST expression in stub: {ast.dump(node)}")


def _extract_func_params(
    func: ast.FunctionDef, *, strip_self: bool = False
) -> list[tuple[str, Any]]:
    """Return [(param_name, default_or_sentinel), ...] for a stub FunctionDef."""
    pos_args = list(func.args.posonlyargs) + list(func.args.args)
    if strip_self and pos_args and pos_args[0].arg == "self":
        pos_args = pos_args[1:]
    defaults = [_NO_DEFAULT] * (len(pos_args) - len(func.args.defaults)) + [
        _eval_ast_default(d) for d in func.args.defaults
    ]
    params = [(arg.arg, default) for arg, default in zip(pos_args, defaults, strict=True)]
    for kw_arg, kw_default in zip(func.args.kwonlyargs, func.args.kw_defaults, strict=True):
        params.append(
            (kw_arg.arg, _NO_DEFAULT if kw_default is None else _eval_ast_default(kw_default))
        )
    return params


def _extract_live_params(obj: Any, *, strip_self: bool = False) -> list[tuple[str, Any]]:
    """Return [(param_name, default_or_sentinel), ...] from a live PyO3 callable."""
    sig = inspect.signature(obj)
    params: list[tuple[str, Any]] = []
    for p in sig.parameters.values():
        if strip_self and not params and p.name == "self":
            continue
        if p.default is inspect.Parameter.empty:
            default: Any = _NO_DEFAULT
        elif p.default is Ellipsis:
            default = _ELLIPSIS_SENTINEL
        else:
            default = p.default
        params.append((p.name, default))
    return params


def _parse_stub() -> tuple[
    dict[str, ast.FunctionDef],
    dict[str, ast.ClassDef],
    set[str],
    dict[str, set[str]],
]:
    """Parse src/wasp2_rust/__init__.pyi into functions, runtime classes, variables, and TypedDicts."""
    tree = ast.parse(STUB_PATH.read_text(encoding="utf-8"), filename=str(STUB_PATH))
    funcs: dict[str, ast.FunctionDef] = {}
    classes: dict[str, ast.ClassDef] = {}
    typed_dicts: dict[str, set[str]] = {}
    variables: set[str] = set()

    # Pass 1: identify TypedDict classes (including subclasses of other TypedDicts).
    all_classes: dict[str, ast.ClassDef] = {
        node.name: node for node in tree.body if isinstance(node, ast.ClassDef)
    }
    typed_dict_names: set[str] = set()
    changed = True
    while changed:
        changed = False
        for name, cls in all_classes.items():
            if name in typed_dict_names:
                continue
            for base in cls.bases:
                base_name = base.id if isinstance(base, ast.Name) else None
                if base_name == "TypedDict" or base_name in typed_dict_names:
                    typed_dict_names.add(name)
                    changed = True
                    break

    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            funcs[node.name] = node
        elif isinstance(node, ast.ClassDef):
            if node.name in typed_dict_names:
                fields = {
                    stmt.target.id
                    for stmt in node.body
                    if isinstance(stmt, ast.AnnAssign) and isinstance(stmt.target, ast.Name)
                }
                typed_dicts[node.name] = fields
            else:
                classes[node.name] = node
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            variables.add(node.target.id)

    return funcs, classes, variables, typed_dicts


def test_wasp2_rust_pyi_matches_live_exports_and_signatures() -> None:
    """Verify 100% parity between src/wasp2_rust/__init__.pyi and live wasp2_rust.__all__."""
    funcs, classes, variables, typed_dicts = _parse_stub()
    stub_symbols = set(funcs) | set(classes) | variables
    live_symbols = set(native.__all__)

    missing_in_stub = sorted(live_symbols - stub_symbols)
    stale_in_stub = sorted(stub_symbols - live_symbols)
    assert not missing_in_stub and not stale_in_stub, (
        f"wasp2_rust/__init__.pyi drift detected:\n"
        f"  missing in stub: {missing_in_stub}\n"
        f"  stale in stub:   {stale_in_stub}"
    )

    assert "dropped_exceeded_max_seqs" in typed_dicts["UnifiedStats"]

    # Verify every top-level function signature (names, order, and defaults).
    for name, func_ast in sorted(funcs.items()):
        live_obj = getattr(native, name)
        assert callable(live_obj), f"{name} is a function in stub but not callable at runtime"
        stub_params = _extract_func_params(func_ast)
        live_params = _extract_live_params(live_obj)
        assert stub_params == live_params, (
            f"Signature mismatch for wasp2_rust.{name}:\n"
            f"  stub: {stub_params}\n"
            f"  live: {live_params}"
        )

    # Verify every PyO3 class constructor and public method signature.
    for cls_name, cls_ast in sorted(classes.items()):
        live_cls = getattr(native, cls_name)
        assert isinstance(live_cls, type), (
            f"{cls_name} is a class in stub but not a type at runtime"
        )

        stub_methods = {
            stmt.name: stmt for stmt in cls_ast.body if isinstance(stmt, ast.FunctionDef)
        }
        assert "__init__" in stub_methods, f"Missing __init__ in stub for {cls_name}"
        assert _extract_func_params(
            stub_methods["__init__"], strip_self=True
        ) == _extract_live_params(live_cls), f"Constructor signature mismatch for {cls_name}"

        stub_public_methods = {m for m in stub_methods if not m.startswith("_")}
        live_public_methods = {
            m for m in dir(live_cls) if not m.startswith("_") and callable(getattr(live_cls, m))
        }
        assert stub_public_methods == live_public_methods, (
            f"Public method drift for {cls_name}: "
            f"missing={sorted(live_public_methods - stub_public_methods)}, "
            f"stale={sorted(stub_public_methods - live_public_methods)}"
        )

        for method_name in sorted(stub_public_methods):
            stub_m_params = _extract_func_params(stub_methods[method_name], strip_self=True)
            live_m_params = _extract_live_params(getattr(live_cls, method_name), strip_self=True)
            assert stub_m_params == live_m_params, (
                f"Method signature mismatch for {cls_name}.{method_name}:\n"
                f"  stub: {stub_m_params}\n"
                f"  live: {live_m_params}"
            )


def test_sphinx_api_automodules_import_cleanly_unmocked() -> None:
    """Every .. automodule:: directive in docs/source/api/*.rst must import unmocked."""
    modules: list[tuple[str, str]] = []
    for rst_path in sorted(API_DOCS_DIR.glob("*.rst")):
        text = rst_path.read_text(encoding="utf-8")
        for mod_name in re.findall(r"^\.\.\s+automodule::\s+([^\s]+)", text, re.MULTILINE):
            modules.append((rst_path.name, mod_name))

    assert len(modules) >= 20, f"Expected >= 20 API automodules, found {len(modules)}"
    for rst_name, mod_name in modules:
        mod = importlib.import_module(mod_name)
        assert mod is not None, f"Failed to import {mod_name} referenced in {rst_name}"


def _resolve_target(spec: str) -> Any:
    mod_name, attr_path = spec.split(":", 1)
    obj: Any = importlib.import_module(mod_name)
    for part in attr_path.split("."):
        obj = getattr(obj, part)
    return obj


def _serialize_signature(obj: Any) -> list[dict[str, Any]]:
    sig = inspect.signature(obj)
    serialized: list[dict[str, Any]] = []
    for param in sig.parameters.values():
        entry: dict[str, Any] = {"name": param.name, "kind": param.kind.name}
        if param.default is inspect.Parameter.empty:
            entry["has_default"] = False
        else:
            entry["has_default"] = True
            entry["default"] = param.default
        serialized.append(entry)
    return serialized


def test_public_python_entrypoint_signatures_match_contract() -> None:
    """Snapshot guard for the 10 public Python entrypoints and AltProjectionIndex methods."""
    contract: dict[str, list[dict[str, Any]]] = json.loads(
        CONTRACT_PATH.read_text(encoding="utf-8")
    )
    assert len(contract) >= 13

    for spec, expected_params in contract.items():
        live_obj = _resolve_target(spec)
        actual_params = _serialize_signature(live_obj)
        assert actual_params == expected_params, (
            f"Public Python API signature changed for {spec}.\n"
            f"If intentional, update {CONTRACT_PATH.relative_to(REPO_ROOT)}.\n"
            f"  expected: {expected_params}\n"
            f"  actual:   {actual_params}"
        )

    # Also ensure no new public callable method on AltProjectionIndex escapes the contract.
    from wasp2.alt_projection import AltProjectionIndex

    contracted_alt_methods = {
        spec.split("AltProjectionIndex.", 1)[1]
        for spec in contract
        if "AltProjectionIndex." in spec
    }
    live_alt_methods = {
        name
        for name, member in inspect.getmembers(AltProjectionIndex)
        if not name.startswith("_") and callable(member)
    }
    assert contracted_alt_methods == live_alt_methods, (
        f"AltProjectionIndex public method set drifted: "
        f"missing={sorted(live_alt_methods - contracted_alt_methods)}, "
        f"stale={sorted(contracted_alt_methods - live_alt_methods)}"
    )
