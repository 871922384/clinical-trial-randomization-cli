"""Deterministic artifact serialization and tamper-evident audit receipts."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
from typing import Any, Iterable, Sequence

from .errors import ClinicalRandError
from .jsonutil import quantize_float, write_json
from .rng import seed_commitment

SCHEMA = "clinical-rand-receipt/1"
TOOL_VERSION = "1.0.0"


def _csv_value(value: Any) -> str:
    if isinstance(value, float):
        quantized = quantize_float(value)
        return "0" if quantized is None else f"{quantized:.12g}"
    return "" if value is None else str(value)


def csv_text(columns: Sequence[str], rows: Iterable[dict[str, Any]]) -> str:
    """Serialize rows with LF line endings and quantized floats."""
    buffer = io.StringIO(newline="")
    writer = csv.DictWriter(
        buffer,
        fieldnames=list(columns),
        extrasaction="ignore",
        lineterminator="\n",
    )
    writer.writeheader()
    for row in rows:
        writer.writerow({column: _csv_value(row.get(column, "")) for column in columns})
    return buffer.getvalue()


def write_text(path: str, text: str) -> None:
    directory = os.path.dirname(os.path.abspath(path))
    if not os.path.isdir(directory):
        raise ClinicalRandError(f"output directory does not exist: {directory}")
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path: str) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(65536), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _sequence_check(rows: Sequence[dict[str, Any]]) -> tuple[bool, str]:
    expected = list(range(1, len(rows) + 1))
    try:
        observed = [int(row["sequence"]) for row in rows]
    except (KeyError, TypeError, ValueError):
        return False, "sequence column must contain integers"
    return observed == expected, "sequence must run 1..N without gaps"


def _block_checks(
    rows: Sequence[dict[str, Any]], parameters: dict
) -> tuple[bool, str]:
    arms = [(item["name"], int(item["weight"])) for item in parameters["arms"]]
    total = sum(weight for _, weight in arms)
    allowed_sizes = {int(size) for size in parameters["block_sizes"]}
    groups: dict[tuple[str, int], list[dict[str, Any]]] = {}
    try:
        for row in rows:
            groups.setdefault((str(row["stratum"]), int(row["block"])), []).append(row)
    except (KeyError, TypeError, ValueError):
        return False, "stratum and block columns must contain valid values"
    for (stratum, block), members in groups.items():
        size = len(members)
        if size not in allowed_sizes:
            return False, f"block {block} in stratum {stratum!r} has disallowed size {size}"
        for name, weight in arms:
            expected = weight * size // total
            observed = sum(1 for member in members if member["arm"] == name)
            if observed != expected:
                return (
                    False,
                    f"block {block} in stratum {stratum!r}: arm {name!r} has {observed}, expected {expected}",
                )
    return True, "every block matches the allocation ratio"


def _count_arms(rows: Sequence[dict[str, Any]], arm_names: Sequence[str]) -> dict[str, int]:
    counts = {name: 0 for name in arm_names}
    for row in rows:
        arm = str(row["arm"])
        if arm not in counts:
            counts[arm] = 0
        counts[arm] += 1
    return counts


def build_receipt(
    result: Any,
    *,
    seed: str | int,
    artifact_filename: str,
    artifact_text: str,
    extra_checks: Sequence[dict] = (),
    notes: Sequence[str] = (),
    input_descriptor: dict | None = None,
) -> dict:
    """Build a receipt describing one generated artifact."""
    rows = list(result.rows)
    arm_names = [item["name"] for item in result.parameters["arms"]]
    arm_counts = _count_arms(rows, arm_names)
    checks: list[dict] = []

    sequence_ok, sequence_detail = _sequence_check(rows)
    checks.append({"name": "sequence_contiguous", "ok": sequence_ok, "detail": sequence_detail})
    counts_ok = sum(arm_counts.values()) == len(rows)
    checks.append(
        {
            "name": "arm_counts_match_rows",
            "ok": counts_ok,
            "detail": f"{sum(arm_counts.values())} labeled rows out of {len(rows)}",
        }
    )
    if result.engine == "permuted-block":
        block_ok, block_detail = _block_checks(rows, result.parameters)
        checks.append({"name": "block_ratio_valid", "ok": block_ok, "detail": block_detail})
        envelope_ok = len({int(row["envelope"]) for row in rows}) == len(rows)
        checks.append(
            {
                "name": "envelopes_unique",
                "ok": envelope_ok,
                "detail": "envelope numbers must be unique",
            }
        )
    checks.extend(extra_checks)

    receipt = {
        "schema": SCHEMA,
        "tool": {"name": "clinical-rand", "version": TOOL_VERSION},
        "engine": result.engine,
        "parameters": result.parameters,
        "seed_commitment_sha256": seed_commitment(seed),
        "artifact": {
            "filename": os.path.basename(artifact_filename),
            "sha256": sha256_text(artifact_text),
            "bytes": len(artifact_text.encode("utf-8")),
            "rows": len(rows),
            "columns": list(result.columns),
        },
        "allocations": {
            "total": len(rows),
            "by_arm": arm_counts,
        },
        "checks": checks,
        "notes": [
            "synthetic_demo_only",
            "the seed itself is not stored; only its one-way SHA-256 commitment is recorded",
            "pass --seed to verify-receipt to recompute the artifact exactly",
            *notes,
        ],
    }
    if result.engine == "permuted-block":
        receipt["allocations"]["by_stratum"] = result.summary["by_stratum"]
    if result.engine == "minimization":
        receipt["allocations"]["by_stratum"] = {}
        receipt["balance"] = result.summary.get("final_balance", {})
    if input_descriptor is not None:
        receipt["input"] = input_descriptor
    return receipt


def write_receipt(path: str, receipt: dict) -> None:
    write_json(path, receipt)


def load_receipt(path: str) -> dict:
    if not os.path.exists(path):
        raise ClinicalRandError(f"receipt not found: {path}")
    try:
        with open(path, "r", encoding="utf-8") as handle:
            receipt = json.load(handle)
    except json.JSONDecodeError as exc:
        raise ClinicalRandError(f"invalid receipt JSON: {exc}") from exc
    if not isinstance(receipt, dict):
        raise ClinicalRandError("receipt must be a JSON object")
    if receipt.get("schema") != SCHEMA:
        raise ClinicalRandError(
            f"unsupported receipt schema: {receipt.get('schema')!r}"
        )
    for key in ("engine", "parameters", "seed_commitment_sha256", "artifact"):
        if key not in receipt:
            raise ClinicalRandError(f"receipt is missing {key!r}")
    return receipt


def _read_csv_rows(path: str) -> tuple[list[str], list[dict[str, str]]]:
    with open(path, "r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        columns = list(reader.fieldnames or [])
        rows = [dict(row) for row in reader]
    return columns, rows


def _check(name: str, ok: bool, detail: str) -> dict:
    return {"name": name, "ok": bool(ok), "detail": detail}


def _recompute(receipt: dict, seed: str | int, input_path: str | None) -> tuple[str, list[dict[str, str]]]:
    from .engines import generate_permuted_block, generate_simple
    from .minimization import run_minimization
    from .parsing import load_records

    parameters = receipt["parameters"]
    arms = [(item["name"], int(item["weight"])) for item in parameters["arms"]]
    engine = receipt["engine"]
    if engine == "permuted-block":
        result = generate_permuted_block(
            arms,
            int(parameters["n_per_stratum"]),
            block_sizes=[int(size) for size in parameters["block_sizes"]],
            strata=[
                (item["name"], list(item["levels"])) for item in parameters["strata"]
            ],
            seed=seed,
        )
    elif engine == "simple":
        result = generate_simple(arms, int(parameters["n"]), seed=seed)
    elif engine == "minimization":
        if not input_path:
            raise ClinicalRandError(
                "recomputing a minimization receipt requires --input participants file"
            )
        records, _ = load_records(
            input_path, required=[parameters["id_col"], *parameters["factors"]]
        )
        result = run_minimization(
            records,
            arms=arms,
            factors=list(parameters["factors"]),
            seed=seed,
            id_col=parameters["id_col"],
            metric=parameters["metric"],
            p_bias=float(parameters["p_bias"]),
        )
    else:
        raise ClinicalRandError(f"cannot recompute unknown engine: {engine!r}")
    return csv_text(result.columns, result.rows), result.rows


def verify_receipt(
    schedule_path: str,
    receipt_path: str,
    *,
    seed: str | int | None = None,
    input_path: str | None = None,
) -> dict:
    """Verify a schedule CSV against its receipt and optional seed."""
    receipt = load_receipt(receipt_path)
    if not os.path.exists(schedule_path):
        raise ClinicalRandError(f"schedule not found: {schedule_path}")
    checks: list[dict] = []
    digest = sha256_file(schedule_path)
    size = os.path.getsize(schedule_path)
    columns, rows = _read_csv_rows(schedule_path)
    artifact = receipt["artifact"]

    checks.append(
        _check(
            "sha256_matches",
            digest == artifact.get("sha256"),
            f"file {digest} vs receipt {artifact.get('sha256')}",
        )
    )
    checks.append(
        _check(
            "byte_size_matches",
            size == artifact.get("bytes"),
            f"file {size} bytes vs receipt {artifact.get('bytes')}",
        )
    )
    checks.append(
        _check(
            "columns_match",
            columns == list(artifact.get("columns", [])),
            f"file columns {columns} vs receipt {artifact.get('columns')}",
        )
    )
    checks.append(
        _check(
            "row_count_matches",
            len(rows) == artifact.get("rows"),
            f"file has {len(rows)} rows, receipt expects {artifact.get('rows')}",
        )
    )

    arm_names = [item["name"] for item in receipt["parameters"]["arms"]]
    observed_counts = _count_arms(rows, arm_names)
    expected_counts = receipt.get("allocations", {}).get("by_arm", {})
    checks.append(
        _check(
            "arm_counts_match",
            observed_counts == expected_counts,
            f"file {observed_counts} vs receipt {expected_counts}",
        )
    )

    sequence_ok, sequence_detail = _sequence_check(rows)
    checks.append(_check("sequence_contiguous", sequence_ok, sequence_detail))

    if receipt["engine"] == "permuted-block":
        block_ok, block_detail = _block_checks(rows, receipt["parameters"])
        checks.append(_check("block_ratio_valid", block_ok, block_detail))
        envelope_ok = len({row.get("envelope") for row in rows}) == len(rows)
        checks.append(
            _check("envelopes_unique", envelope_ok, "envelope numbers must be unique")
        )

    if receipt["engine"] == "minimization" and input_path:
        input_digest = sha256_file(input_path)
        expected_input = receipt.get("input", {}).get("sha256")
        checks.append(
            _check(
                "input_sha256_matches",
                expected_input is not None and input_digest == expected_input,
                f"input {input_digest} vs receipt {expected_input}",
            )
        )

    if seed is not None:
        if receipt["engine"] == "minimization" and not input_path:
            checks.append(
                _check(
                    "seed_recomputation",
                    True,
                    "skipped: minimization recomputation requires --input",
                )
            )
        else:
            regenerated_text, _ = _recompute(receipt, seed, input_path)
            regenerated_digest = sha256_text(regenerated_text)
            checks.append(
                _check(
                    "seed_recomputation",
                    regenerated_digest == artifact.get("sha256"),
                    f"regenerated {regenerated_digest} vs receipt {artifact.get('sha256')}",
                )
            )
    else:
        checks.append(
            _check(
                "seed_recomputation",
                True,
                "skipped: no --seed supplied; only file digest and structure were checked",
            )
        )

    ok = all(item["ok"] for item in checks)
    return {
        "schema": "clinical-rand-verification/1",
        "ok": ok,
        "engine": receipt["engine"],
        "schedule": {
            "path": os.path.basename(schedule_path),
            "sha256": digest,
            "bytes": size,
            "rows": len(rows),
        },
        "receipt": {
            "path": os.path.basename(receipt_path),
            "seed_commitment_sha256": receipt["seed_commitment_sha256"],
        },
        "checks": checks,
    }
