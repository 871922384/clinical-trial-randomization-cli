"""Deterministic JSON helpers.

The project promises byte-stable artifacts across macOS, glibc Linux and
different CPython builds.  Statistical tails can differ in the last bits
between platforms, so every float that leaves the tool is rounded to a fixed
number of significant digits.  Non-finite values become ``null`` rather than
``NaN``/``Infinity`` so the output remains strict JSON.
"""

from __future__ import annotations

import json
import math
from typing import Any

SIG_DIGITS = 12


def quantize_float(value: float, digits: int = SIG_DIGITS) -> float | None:
    """Round a float to ``digits`` significant digits, or ``None`` if non-finite."""
    if not math.isfinite(value):
        return None
    if value == 0.0:
        return 0.0
    rounded = float(f"{value:.{digits}g}")
    # Avoid emitting "-0.0" from tiny negative values that round to zero.
    if rounded == 0.0:
        return 0.0
    return rounded


def quantize(value: Any, digits: int = SIG_DIGITS) -> Any:
    """Recursively quantize floats inside containers."""
    if isinstance(value, float):
        return quantize_float(value, digits)
    if isinstance(value, dict):
        return {str(key): quantize(item, digits) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [quantize(item, digits) for item in value]
    return value


def dumps(value: Any, *, indent: int | None = 2, quantize_floats: bool = True) -> str:
    """Serialize to deterministic JSON text with a trailing newline."""
    payload = quantize(value) if quantize_floats else value
    if indent is None:
        text = json.dumps(
            payload,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
    else:
        text = json.dumps(
            payload,
            ensure_ascii=False,
            sort_keys=True,
            indent=indent,
            allow_nan=False,
        )
    return text + "\n"


def canonical_bytes(value: Any) -> bytes:
    """Compact UTF-8 JSON bytes used for hashing and equality checks."""
    return dumps(value, indent=None).encode("utf-8")


def write_json(path: str, value: Any) -> None:
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(dumps(value, indent=2))
