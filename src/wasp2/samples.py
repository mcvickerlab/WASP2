"""Normalize ordered name selections shared by command-line entry points."""

from collections.abc import Sequence
from pathlib import Path


def normalize_names(
    value: str | Sequence[str] | None, *, label: str = "sample"
) -> list[str] | None:
    """Expand comma lists and files, preserving first occurrence and input order."""
    if value is None:
        return None
    entries = [value] if isinstance(value, str) else value
    names: list[str] = []
    seen: set[str] = set()
    for entry in entries:
        entry = entry.strip()
        path = Path(entry)
        text = path.read_text() if entry and path.is_file() else entry
        for line in text.splitlines():
            for token in line.split(","):
                name = token.strip()
                if name and name not in seen:
                    names.append(name)
                    seen.add(name)
    if not names:
        raise ValueError(f"No {label} names supplied")
    return names
