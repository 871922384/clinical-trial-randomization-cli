"""Parsing and input helpers shared by the CLI and the library."""

from __future__ import annotations

import csv
import json
import os
from typing import Any, Iterable

from .errors import ClinicalRandError

ArmSpec = tuple[str, int]
StratumSpec = tuple[str, list[str]]


def _clean(text: str) -> str:
    return text.strip()


def parse_ratio(spec: str) -> list[ArmSpec]:
    """Parse ``"Control:1,Treatment:2"`` into ordered ``[(name, weight), ...]``.

    A bare name defaults to weight 1, and ``=`` is accepted in place of ``:``.
    """
    if not spec or not spec.strip():
        raise ClinicalRandError("allocation spec must not be empty")
    arms: list[ArmSpec] = []
    seen: set[str] = set()
    for chunk in spec.split(","):
        chunk = _clean(chunk)
        if not chunk:
            raise ClinicalRandError(f"empty arm in allocation spec: {spec!r}")
        if ":" in chunk:
            name, weight_text = chunk.rsplit(":", 1)
        elif "=" in chunk:
            name, weight_text = chunk.rsplit("=", 1)
        else:
            name, weight_text = chunk, "1"
        name = _clean(name)
        weight_text = _clean(weight_text)
        if not name:
            raise ClinicalRandError(f"arm name missing in {chunk!r}")
        if name in seen:
            raise ClinicalRandError(f"duplicate arm name: {name!r}")
        try:
            weight = int(weight_text)
        except ValueError as exc:
            raise ClinicalRandError(
                f"arm weight for {name!r} must be a positive integer, got {weight_text!r}"
            ) from exc
        if weight <= 0:
            raise ClinicalRandError(
                f"arm weight for {name!r} must be a positive integer, got {weight}"
            )
        seen.add(name)
        arms.append((name, weight))
    if len(arms) < 2:
        raise ClinicalRandError("at least two arms are required")
    return arms


def parse_strata(spec: str | None) -> list[StratumSpec]:
    """Parse ``"site=A,B;sex=F,M"`` into ordered factor specifications."""
    if spec is None or not spec.strip():
        return []
    factors: list[StratumSpec] = []
    seen: set[str] = set()
    for segment in spec.split(";"):
        segment = _clean(segment)
        if not segment:
            raise ClinicalRandError(f"empty stratum segment in {spec!r}")
        if "=" not in segment:
            raise ClinicalRandError(
                f"stratum segment must look like name=level1,level2: {segment!r}"
            )
        name, levels_text = segment.split("=", 1)
        name = _clean(name)
        if not name:
            raise ClinicalRandError(f"stratum factor name missing in {segment!r}")
        if name in seen:
            raise ClinicalRandError(f"duplicate stratum factor: {name!r}")
        levels = [_clean(level) for level in levels_text.split(",")]
        if not levels or any(not level for level in levels):
            raise ClinicalRandError(f"stratum factor {name!r} has an empty level")
        if len(set(levels)) != len(levels):
            raise ClinicalRandError(f"stratum factor {name!r} has duplicate levels")
        seen.add(name)
        factors.append((name, levels))
    return factors


def parse_block_sizes(spec: str | None) -> list[int] | None:
    """Parse ``"4,6,8"`` into a de-duplicated ordered list of block sizes."""
    if spec is None or not spec.strip():
        return None
    sizes: list[int] = []
    for chunk in spec.split(","):
        chunk = _clean(chunk)
        if not chunk:
            raise ClinicalRandError(f"empty block size in {spec!r}")
        try:
            size = int(chunk)
        except ValueError as exc:
            raise ClinicalRandError(f"block sizes must be integers, got {chunk!r}") from exc
        if size <= 0:
            raise ClinicalRandError(f"block sizes must be positive, got {size}")
        if size not in sizes:
            sizes.append(size)
    return sizes


def parse_columns(spec: str | None) -> list[str]:
    if spec is None or not spec.strip():
        return []
    values = [_clean(part) for part in spec.split(",")]
    if any(not value for value in values):
        raise ClinicalRandError(f"empty column name in {spec!r}")
    if len(set(values)) != len(values):
        raise ClinicalRandError(f"duplicate column name in {spec!r}")
    return values


def normalize_seed(seed: str | int) -> str:
    if isinstance(seed, bool):
        raise ClinicalRandError("seed must be a string or an integer")
    if isinstance(seed, int):
        return str(seed)
    text = str(seed)
    if not text:
        raise ClinicalRandError("seed must not be empty")
    return text


def _require_columns(records: list[dict[str, Any]], columns: Iterable[str], source: str) -> None:
    if not records:
        raise ClinicalRandError(f"{source} contains no records")
    available = set(records[0].keys())
    missing = [column for column in columns if column not in available]
    if missing:
        raise ClinicalRandError(
            f"{source} is missing required column(s): {', '.join(missing)}"
        )


def load_records(path: str, *, required: Iterable[str] = ()) -> tuple[list[dict[str, Any]], list[str]]:
    """Load a CSV file or a JSON array/object from ``path``.

    Returns ``(records, columns)``.  JSON accepts either a list of objects or an
    object with a ``"rows"`` list.
    """
    if not os.path.exists(path):
        raise ClinicalRandError(f"input file not found: {path}")
    extension = os.path.splitext(path)[1].lower()
    if extension == ".json":
        try:
            with open(path, "r", encoding="utf-8") as handle:
                payload = json.load(handle)
        except json.JSONDecodeError as exc:
            raise ClinicalRandError(f"invalid JSON in {path}: {exc}") from exc
        if isinstance(payload, dict) and isinstance(payload.get("rows"), list):
            payload = payload["rows"]
        if not isinstance(payload, list) or not payload:
            raise ClinicalRandError(f"{path} must contain a non-empty JSON array of objects")
        records: list[dict[str, Any]] = []
        columns: list[str] = []
        for index, item in enumerate(payload, start=1):
            if not isinstance(item, dict):
                raise ClinicalRandError(f"JSON record {index} is not an object")
            record = {str(key): value for key, value in item.items()}
            records.append(record)
            for key in record:
                if key not in columns:
                    columns.append(key)
        _require_columns(records, required, path)
        return records, columns
    try:
        with open(path, "r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            columns = list(reader.fieldnames or [])
            records = [dict(row) for row in reader]
    except OSError as exc:
        raise ClinicalRandError(f"cannot read {path}: {exc}") from exc
    if not columns:
        raise ClinicalRandError(f"{path} has no header row")
    _require_columns(records, required, path)
    return records, columns


def parse_float(value: Any, *, field: str, record: int | None = None) -> float:
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError) as exc:
        location = f" in record {record}" if record is not None else ""
        raise ClinicalRandError(f"{field}{location} is not numeric: {value!r}") from exc
    if number != number or number in (float("inf"), float("-inf")):
        location = f" in record {record}" if record is not None else ""
        raise ClinicalRandError(f"{field}{location} is not finite: {value!r}")
    return number


def parse_int(value: Any, *, field: str) -> int:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError) as exc:
        raise ClinicalRandError(f"{field} must be an integer, got {value!r}") from exc
