"""Audit layer: deterministic CSV, SHA-256 manifests, balance statistics, CONSORT text.

Statistical tails are evaluated with :mod:`decimal` at 60 significant digits, so
the reported chi-square p-values are identical on macOS, glibc and any other
platform. Floating point values are quantised before they enter JSON, keeping
the manifest byte-reproducible.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
from decimal import Decimal, localcontext
from fractions import Fraction
from typing import Iterable, Mapping, Sequence

from .algorithms import AllocationResult, Assignment
from . import __version__

__all__ = [
    "ALLOCATION_COLUMNS",
    "sha256_text",
    "render_allocation_csv",
    "build_manifest",
    "manifest_json",
    "render_audit_markdown",
    "verify_allocation",
    "chi_square_independence",
    "fisher_exact_2x2",
]

SCHEMA = "rct-rand-audit/1.0"
ALLOCATION_COLUMNS = [
    "subject_id",
    "allocation_order",
    "stratum",
    "block_id",
    "block_size",
    "block_position",
    "arm",
]

_PI = Decimal(
    "3.14159265358979323846264338327950288419716939937510582097494459230781640628620899"
)
_DECIMAL_PREC = 60
_TINY = Decimal("1e-55")


# ---------------------------------------------------------------------------
# Deterministic serialization helpers
# ---------------------------------------------------------------------------


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def quantize_float(value: float | Decimal | None, sig: int = 12) -> float | None:
    """Round to ``sig`` significant digits and map non-finite values to None.

    JSON output must not depend on the last bits of libm results, so every
    float that reaches a manifest passes through this function.
    """
    if value is None:
        return None
    number = float(value)
    if not math.isfinite(number):
        return None
    if number == 0.0:
        return 0.0
    rounded = float(f"{number:.{sig}g}")
    return 0.0 if rounded == 0.0 else rounded


def _ordered_counts(items: Iterable[str], arms: Sequence[str]) -> dict[str, int]:
    counts = {arm: 0 for arm in arms}
    for arm in items:
        counts[arm] += 1
    return counts


def _ratio_met(counts: Mapping[str, int], ratio: Sequence[int], total: int) -> bool:
    target_sum = sum(ratio)
    return all(counts[arm] * target_sum == total * share for arm, share in zip(counts, ratio))


def render_allocation_csv(result: AllocationResult) -> str:
    """Serialize the allocation table with fixed columns, LF endings and UTF-8."""
    extra = list(result.factors) if result.factors else []
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(ALLOCATION_COLUMNS + extra)
    for item in result.assignments:
        writer.writerow(
            [
                item.subject_id,
                item.order,
                item.stratum,
                item.block_id,
                item.block_size,
                item.block_position,
                item.arm,
            ]
            + [item.factors.get(name, "") for name in extra]
        )
    return buffer.getvalue()


# ---------------------------------------------------------------------------
# Exact chi-square tail via Decimal
# ---------------------------------------------------------------------------


def _gamma_denominator(df: int) -> Decimal:
    """Gamma(df/2) evaluated exactly for integer or half-integer arguments."""
    if df <= 0:
        raise ValueError("degrees of freedom must be positive")
    if df % 2 == 0:
        return Decimal(math.factorial(df // 2 - 1))
    m = (df - 1) // 2
    numerator = math.factorial(2 * m)
    denominator = (4**m) * math.factorial(m)
    return Decimal(numerator) / Decimal(denominator) * _PI.sqrt()


def _gamma_q(df: int, x: Decimal) -> Decimal:
    """Regularized upper incomplete gamma Q(df/2, x) with Decimal arithmetic."""
    with localcontext() as ctx:
        ctx.prec = _DECIMAL_PREC
        if x <= 0:
            return Decimal(1)
        a = Decimal(df) / Decimal(2)
        gamma = _gamma_denominator(df)
        xa = (a * x.ln()).exp()
        if x < a + 1:
            ap = a
            term = Decimal(1) / a
            total = term
            for _ in range(20000):
                ap += 1
                term *= x / ap
                total += term
                if abs(term) < abs(total) * Decimal("1e-50"):
                    break
            p = total * (-x).exp() * xa / gamma
            q = Decimal(1) - p
        else:
            b = x + 1 - a
            c = Decimal(1) / _TINY
            d = Decimal(1) / b
            h = d
            for i in range(1, 20000):
                an = -Decimal(i) * (Decimal(i) - a)
                b += 2
                d = an * d + b
                if abs(d) < _TINY:
                    d = _TINY
                c = b + an / c
                if abs(c) < _TINY:
                    c = _TINY
                d = Decimal(1) / d
                delta = d * c
                h *= delta
                if abs(delta - 1) < Decimal("1e-50"):
                    break
            q = (-x).exp() * xa / gamma * h
        if q < 0:
            return Decimal(0)
        if q > 1:
            return Decimal(1)
        return q


def chi_square_independence(table: Sequence[Sequence[int]]) -> dict:
    """Pearson chi-square test of independence for an r x c count table.

    Returns a dict with ``statistic`` and ``p_value`` as Decimal objects plus
    ``df`` and ``sparse`` (any expected count below 5).
    """
    rows = [list(map(int, row)) for row in table]
    if not rows or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("contingency table must be a non-empty rectangle")
    col_totals = [sum(row[j] for row in rows) for j in range(len(rows[0]))]
    row_totals = [sum(row) for row in rows]
    total = sum(row_totals)
    if total <= 0:
        raise ValueError("contingency table is empty")
    df = (len(rows) - 1) * (len(rows[0]) - 1)
    with localcontext() as ctx:
        ctx.prec = _DECIMAL_PREC
        total_d = Decimal(total)
        statistic = Decimal(0)
        sparse = False
        for i, row in enumerate(rows):
            for j, observed in enumerate(row):
                expected = Decimal(row_totals[i] * col_totals[j]) / total_d
                if expected < 5:
                    sparse = True
                delta = Decimal(observed) - expected
                statistic += delta * delta / expected
        p_value = Decimal(1) if df == 0 else _gamma_q(df, statistic / 2)
    return {
        "statistic": statistic,
        "df": df,
        "p_value": p_value,
        "sparse": sparse,
    }


def fisher_exact_2x2(table: Sequence[Sequence[int]]) -> dict:
    """Two-sided Fisher exact test for a 2x2 table using exact rational arithmetic."""
    rows = [list(map(int, row)) for row in table]
    if len(rows) != 2 or any(len(row) != 2 for row in rows):
        raise ValueError("Fisher exact test requires a 2x2 table")
    (a, b), (c, d) = rows
    n = a + b + c + d
    row1 = a + b
    col1 = a + c
    denominator = math.comb(n, col1)

    def probability(x: int) -> Fraction:
        return Fraction(math.comb(row1, x) * math.comb(n - row1, col1 - x), denominator)

    observed = probability(a)
    p_value = sum(
        (prob for x in range(max(0, col1 - (n - row1)), min(row1, col1) + 1) if (prob := probability(x)) <= observed),
        Fraction(0),
    )
    return {
        "p_value": p_value,
        "odds_ratio": None if b * c == 0 else (a * d) / (b * c),
    }


# ---------------------------------------------------------------------------
# Manifest
# ---------------------------------------------------------------------------


def _stratum_table(result: AllocationResult) -> tuple[list[str], list[list[int]]]:
    labels: list[str] = []
    for item in result.assignments:
        if item.stratum not in labels:
            labels.append(item.stratum)
    if not labels:
        labels = [""]
    table: list[list[int]] = []
    for label in labels:
        row = {arm: 0 for arm in result.arms}
        for item in result.assignments:
            if item.stratum == label:
                row[item.arm] += 1
        table.append([row[arm] for arm in result.arms])
    return labels, table


def _factor_balance(result: AllocationResult) -> list[dict]:
    if not result.factors:
        return []
    entries: list[dict] = []
    for factor, levels in result.factors.items():
        for level in levels:
            counts = {arm: 0 for arm in result.arms}
            for item in result.assignments:
                if item.factors.get(factor) == level:
                    counts[item.arm] += 1
            normalised = [
                counts[arm] / share for arm, share in zip(result.arms, result.ratio)
            ]
            entries.append(
                {
                    "factor": factor,
                    "level": level,
                    "counts": counts,
                    "normalised_range": quantize_float(
                        max(normalised) - min(normalised)
                    ),
                }
            )
    return entries


def build_manifest(
    result: AllocationResult,
    allocation_text: str,
    allocation_filename: str,
) -> dict:
    """Assemble the audit manifest for one allocation run."""
    arms = list(result.arms)
    counts = _ordered_counts((item.arm for item in result.assignments), arms)
    total = len(result.assignments)
    target_total = sum(result.ratio)
    proportions = {
        arm: quantize_float(counts[arm] / total if total else 0.0) for arm in arms
    }
    targets = {arm: quantize_float(share / target_total) for arm, share in zip(arms, result.ratio)}

    labels, table = _stratum_table(result)
    if total == 0:
        balance = {
            "statistic": Decimal(0),
            "df": 0,
            "p_value": Decimal(1),
            "sparse": False,
        }
    else:
        balance = chi_square_independence(table)
    fisher = None
    if len(table) == 2 and len(arms) == 2:
        fisher = {"p_value": quantize_float(float(fisher_exact_2x2(table)["p_value"]))}

    ratio_checked = result.algorithm in {"permuted_block", "stratified_block"}
    strata_rows = []
    for label, row in zip(labels, table):
        counts_row = {arm: count for arm, count in zip(arms, row)}
        strata_rows.append(
            {
                "stratum": label,
                "counts": counts_row,
                "total": sum(row),
                "target_ratio_met": (
                    _ratio_met(counts_row, result.ratio, sum(row))
                    if ratio_checked
                    else None
                ),
            }
        )

    blocks = []
    for block in result.blocks:
        blocks.append(
            {
                "block_id": block["block_id"],
                "stratum": block["stratum"],
                "planned_size": block["planned_size"],
                "allocated": block["allocated"],
                "complete": block["complete"],
                "counts": block["counts"],
                "exact_ratio": block["exact_ratio"] if block["complete"] else None,
            }
        )

    parameters: dict = {}
    if result.block_sizes:
        parameters["block_sizes"] = list(result.block_sizes)
    if result.strata:
        parameters["strata"] = {name: list(levels) for name, levels in result.strata.items()}
    if result.factors:
        parameters["factors"] = {name: list(levels) for name, levels in result.factors.items()}
    if result.weights:
        parameters["weights"] = {
            name: quantize_float(value) for name, value in result.weights.items()
        }
    if result.p_bias is not None:
        parameters["p_bias"] = quantize_float(result.p_bias)
    if result.criterion:
        parameters["criterion"] = result.criterion

    allocation_hash = sha256_text(allocation_text)
    manifest = {
        "schema": SCHEMA,
        "tool": {
            "name": "clinical-trial-randomization-cli",
            "version": __version__,
            "prng": "SplitMix64 (integer-only, platform independent)",
        },
        "algorithm": result.algorithm,
        "method_label": result.method_label,
        "seed": result.seed,
        "arms": arms,
        "ratio": list(result.ratio),
        "n": total,
        "parameters": parameters,
        "allocation": {
            "file": allocation_filename,
            "sha256": allocation_hash,
            "rows": total,
            "counts": counts,
            "proportions": proportions,
            "target_proportions": targets,
        },
        "blocks": blocks,
        "strata": strata_rows,
        "balance": {
            "test": "pearson_chi_square",
            "statistic": quantize_float(balance["statistic"]),
            "df": balance["df"],
            "p_value": quantize_float(balance["p_value"]),
            "sparse_expected_counts": balance["sparse"],
            "fisher_exact_2x2": fisher,
        },
        "factor_balance": _factor_balance(result),
        "consort": consort_paragraph(result, allocation_hash),
    }
    return manifest


def manifest_json(manifest: Mapping) -> str:
    return json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=True) + "\n"


# ---------------------------------------------------------------------------
# CONSORT text
# ---------------------------------------------------------------------------


def _join_words(items: Sequence[str]) -> str:
    if len(items) == 1:
        return items[0]
    if len(items) == 2:
        return f"{items[0]} and {items[1]}"
    return ", ".join(items[:-1]) + f", and {items[-1]}"


def consort_paragraph(result: AllocationResult, allocation_sha256: str) -> str:
    """Draft a CONSORT-style randomization methods paragraph (synthetic demo)."""
    arms = _join_words(result.arms)
    ratio = ":".join(str(value) for value in result.ratio)
    sentences: list[str] = []

    if result.algorithm == "simple":
        sentences.append(
            f"Participants were randomly assigned to {arms} in a {ratio} ratio using "
            "computer-generated simple randomization, with each allocation made "
            "independently from a fixed allocation probability."
        )
    elif result.algorithm == "permuted_block":
        sizes = ", ".join(str(size) for size in result.block_sizes or [])
        sentences.append(
            f"Participants were randomly assigned to {arms} in a {ratio} ratio using "
            f"computer-generated permuted block randomization with randomly varying "
            f"block sizes ({sizes}). Every complete block contained exactly the "
            "planned allocation ratio, and the final block was truncated if necessary."
        )
    elif result.algorithm == "stratified_block":
        sizes = ", ".join(str(size) for size in result.block_sizes or [])
        factors = []
        for name, levels in (result.strata or {}).items():
            factors.append(f"{name} ({', '.join(levels)})")
        stratum_count = 1
        for levels in (result.strata or {}).values():
            stratum_count *= len(levels)
        sentences.append(
            f"Participants were randomly assigned to {arms} in a {ratio} ratio using "
            f"computer-generated permuted block randomization with randomly varying "
            f"block sizes ({sizes}), stratified by {' and '.join(factors)}. A separate "
            f"allocation sequence was generated independently within each of the "
            f"{stratum_count} strata."
        )
    else:
        factors = ", ".join((result.factors or {}).keys())
        weights = ", ".join(
            f"{name}={value:g}" for name, value in (result.weights or {}).items()
        )
        criterion = "range" if result.criterion == "range" else "variance"
        sentences.append(
            f"Participants were allocated to {arms} in a {ratio} ratio using "
            f"covariate-adaptive minimization (Pocock-Simon, 1975) across the "
            f"prognostic factors {factors} (factor weights: {weights}). Each "
            f"allocation minimised the weighted marginal {criterion} imbalance, with "
            f"a biased-coin probability of {result.p_bias:g} for the least imbalanced "
            "arm and uniform selection among the remaining arms otherwise."
        )

    sentences.append(
        f"The allocation sequence was generated with the deterministic SplitMix64 "
        f"pseudorandom generator using seed {result.seed} and archived together with "
        f"its SHA-256 digest ({allocation_sha256}). The digest and the complete "
        "allocation table allow independent verification of the sequence after "
        "database lock."
    )
    sentences.append(
        "Allocation concealment should be maintained with sequentially numbered, "
        "opaque, sealed envelopes or a central web/IVR randomization service; the "
        "sequence must not be accessible to participants, recruiters or outcome "
        "assessors. Reporting follows the CONSORT 2010 statement."
    )
    return " ".join(sentences)


# ---------------------------------------------------------------------------
# Markdown certificate
# ---------------------------------------------------------------------------


def _fmt(value: float | None, digits: int = 6) -> str:
    if value is None:
        return "n/a"
    return f"{value:.{digits}f}"


def render_audit_markdown(
    result: AllocationResult,
    manifest: Mapping,
    allocation_filename: str,
    manifest_filename: str = "manifest.json",
) -> str:
    """Render a human-readable audit certificate in Markdown."""
    lines: list[str] = []
    allocation = manifest["allocation"]
    lines.append("# Randomization Audit Certificate")
    lines.append("")
    lines.append(
        "> Synthetic methodological demonstration (`synthetic_demo_only`). "
        "No patient data are present."
    )
    lines.append("")
    lines.append(f"- Method: **{manifest['method_label']}**")
    lines.append(f"- Seed: `{manifest['seed']}`")
    lines.append(f"- Arms: {', '.join(manifest['arms'])}")
    lines.append(
        f"- Allocation ratio: {' : '.join(str(value) for value in manifest['ratio'])}"
    )
    lines.append(f"- Participants: **{manifest['n']}**")
    lines.append(f"- Allocation file: `{allocation_filename}`")
    lines.append(f"- SHA-256: `{allocation['sha256']}`")
    lines.append("")

    if result.block_sizes:
        lines.append(
            "Block sizes: " + ", ".join(str(size) for size in result.block_sizes)
        )
        lines.append("")
    if result.strata:
        descriptions = [
            f"{name} = {', '.join(levels)}" for name, levels in result.strata.items()
        ]
        lines.append("Strata: " + "; ".join(descriptions))
        lines.append("")

    lines.append("## Allocation summary")
    lines.append("")
    header = "| Arm | n | Observed share | Target share |"
    lines.append(header)
    lines.append("| --- | ---: | ---: | ---: |")
    for arm in manifest["arms"]:
        lines.append(
            f"| {arm} | {allocation['counts'][arm]} | "
            f"{_fmt(allocation['proportions'][arm])} | "
            f"{_fmt(allocation['target_proportions'][arm])} |"
        )
    lines.append("")

    lines.append("## Stratum balance")
    lines.append("")
    lines.append("| Stratum | " + " | ".join(manifest["arms"]) + " | Total | Ratio met |")
    lines.append("| --- | " + " | ".join("---:" for _ in manifest["arms"]) + " | ---: | :---: |")
    for row in manifest["strata"]:
        counts = " | ".join(str(row["counts"][arm]) for arm in manifest["arms"])
        met = row["target_ratio_met"]
        mark = "n/a" if met is None else ("yes" if met else "no")
        lines.append(f"| {row['stratum'] or 'all'} | {counts} | {row['total']} | {mark} |")
    lines.append("")
    if any(block["complete"] is False for block in manifest["blocks"]):
        lines.append(
            "The final block is incomplete by design; the exact allocation ratio is "
            "guaranteed within every complete block."
        )
        lines.append("")

    balance = manifest["balance"]
    lines.append("## Independence test")
    lines.append("")
    if balance["df"] == 0:
        lines.append(
            "Chi-square is not applicable because the table has a single stratum. "
            "Use a stratified design to obtain a stratum-by-arm independence test."
        )
    else:
        lines.append(
            f"Pearson chi-square = {_fmt(balance['statistic'], 4)}, "
            f"df = {balance['df']}, p = {_fmt(balance['p_value'])}."
        )
    if balance["sparse_expected_counts"]:
        lines.append(
            "Some expected cell counts are below 5; interpret the asymptotic test "
            "with caution and prefer exact methods for sparse strata."
        )
    if balance.get("fisher_exact_2x2"):
        lines.append(
            f"Two-sided Fisher exact p = {_fmt(balance['fisher_exact_2x2']['p_value'])}."
        )
    lines.append("")

    if manifest["blocks"]:
        complete = sum(1 for block in manifest["blocks"] if block["complete"])
        exact = sum(1 for block in manifest["blocks"] if block["exact_ratio"])
        lines.append("## Block integrity")
        lines.append("")
        lines.append(
            f"{complete} of {len(manifest['blocks'])} blocks completed; "
            f"{exact} complete blocks matched the planned ratio exactly."
        )
        lines.append("")

    if manifest["factor_balance"]:
        lines.append("## Marginal factor balance")
        lines.append("")
        lines.append("| Factor | Level | " + " | ".join(manifest["arms"]) + " | Normalised range |")
        lines.append(
            "| --- | --- | " + " | ".join("---:" for _ in manifest["arms"]) + " | ---: |"
        )
        for row in manifest["factor_balance"]:
            counts = " | ".join(str(row["counts"][arm]) for arm in manifest["arms"])
            lines.append(
                f"| {row['factor']} | {row['level']} | {counts} | "
                f"{_fmt(row['normalised_range'], 3)} |"
            )
        lines.append("")

    lines.append("## CONSORT methods draft")
    lines.append("")
    lines.append("> " + manifest["consort"])
    lines.append("")

    lines.append("## Reproduction and verification")
    lines.append("")
    lines.append("```bash")
    lines.append(
        "rct-rand verify " + allocation_filename + " --manifest " + manifest_filename
    )
    lines.append("```")
    lines.append("")
    lines.append(
        "Re-running the generator with the same seed, arms, ratio and algorithm "
        "parameters must reproduce the allocation CSV byte for byte, and therefore "
        "the same SHA-256 digest."
    )
    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Verification
# ---------------------------------------------------------------------------


def _check(checks: list[dict], name: str, ok: bool, detail: str) -> None:
    checks.append({"name": name, "ok": bool(ok), "detail": detail})


def _parse_allocation_csv(text: str) -> tuple[list[dict], list[str]]:
    reader = csv.DictReader(io.StringIO(text))
    if reader.fieldnames is None:
        raise ValueError("allocation CSV has no header")
    missing = [column for column in ALLOCATION_COLUMNS if column not in reader.fieldnames]
    if missing:
        raise ValueError(f"allocation CSV is missing columns: {', '.join(missing)}")
    rows = []
    for index, row in enumerate(reader, start=2):
        if not row.get("subject_id"):
            raise ValueError(f"allocation CSV row {index} has an empty subject_id")
        if not row.get("arm"):
            raise ValueError(f"allocation CSV row {index} has an empty arm")
        try:
            order = int(row["allocation_order"])
            block_id = int(row["block_id"] or 0)
            block_size = int(row["block_size"] or 0)
            block_position = int(row["block_position"] or 0)
        except ValueError as exc:
            raise ValueError(f"allocation CSV row {index} has a non-integer field") from exc
        rows.append(
            {
                "subject_id": row["subject_id"],
                "order": order,
                "stratum": row.get("stratum", "") or "",
                "block_id": block_id,
                "block_size": block_size,
                "block_position": block_position,
                "arm": row["arm"],
                "raw": row,
            }
        )
    return rows, list(reader.fieldnames)


def verify_allocation(csv_text: str, manifest: Mapping) -> dict:
    """Verify a CSV against its manifest; returns a structured report."""
    checks: list[dict] = []
    errors: list[str] = []

    _check(
        checks,
        "manifest schema",
        manifest.get("schema") == SCHEMA,
        f"expected {SCHEMA}, found {manifest.get('schema')!r}",
    )

    actual_hash = sha256_text(csv_text)
    expected_hash = str(manifest.get("allocation", {}).get("sha256", ""))
    hash_ok = actual_hash == expected_hash
    _check(
        checks,
        "SHA-256 digest",
        hash_ok,
        f"manifest {expected_hash} | file {actual_hash}",
    )
    if not hash_ok:
        errors.append(
            f"SHA-256 mismatch: manifest records {expected_hash} but the file hashes to {actual_hash}"
        )

    try:
        rows, columns = _parse_allocation_csv(csv_text)
    except ValueError as exc:
        _check(checks, "CSV structure", False, str(exc))
        errors.append(str(exc))
        return {"ok": False, "checks": checks, "errors": errors, "actual_sha256": actual_hash}

    arms = list(manifest.get("arms", []))
    ratio = list(manifest.get("ratio", []))
    n_expected = int(manifest.get("n", -1))
    _check(
        checks,
        "row count",
        len(rows) == n_expected,
        f"manifest {n_expected} | file {len(rows)}",
    )
    if len(rows) != n_expected:
        errors.append(f"row count mismatch: manifest {n_expected}, file {len(rows)}")

    ids = [row["subject_id"] for row in rows]
    _check(
        checks,
        "unique subject ids",
        len(set(ids)) == len(ids),
        f"{len(set(ids))} unique of {len(ids)}",
    )
    orders = [row["order"] for row in rows]
    _check(
        checks,
        "unique allocation order",
        len(set(orders)) == len(orders),
        f"{len(set(orders))} unique of {len(orders)}",
    )

    unknown = sorted({row["arm"] for row in rows} - set(arms))
    _check(checks, "arm labels", not unknown, f"unknown arms: {unknown}" if unknown else "all known")

    counts = _ordered_counts((row["arm"] for row in rows), arms)
    manifest_counts = manifest.get("allocation", {}).get("counts", {})
    counts_ok = all(counts.get(arm, 0) == manifest_counts.get(arm) for arm in arms)
    _check(
        checks,
        "arm counts",
        counts_ok,
        f"file {counts} | manifest {manifest_counts}",
    )
    if not counts_ok:
        errors.append(f"arm counts differ: file {counts}, manifest {manifest_counts}")

    # Blocks ----------------------------------------------------------------
    manifest_blocks = {int(block["block_id"]): block for block in manifest.get("blocks", [])}
    file_blocks: dict[int, list[dict]] = {}
    for row in rows:
        if row["block_id"] > 0:
            file_blocks.setdefault(row["block_id"], []).append(row)
    block_ok = True
    block_detail = []
    for block_id, block_rows in sorted(file_blocks.items()):
        planned = manifest_blocks.get(block_id)
        if planned is None:
            block_ok = False
            block_detail.append(f"block {block_id} absent from manifest")
            continue
        if len(block_rows) != planned.get("allocated"):
            block_ok = False
            block_detail.append(
                f"block {block_id}: {len(block_rows)} rows vs {planned.get('allocated')} recorded"
            )
            continue
        if block_rows[0]["block_size"] != planned.get("planned_size"):
            block_ok = False
            block_detail.append(f"block {block_id}: declared size differs from manifest")
            continue
        if len(block_rows) == planned.get("planned_size"):
            block_counts = _ordered_counts((row["arm"] for row in block_rows), arms)
            if not _ratio_met(block_counts, ratio, len(block_rows)):
                block_ok = False
                block_detail.append(f"block {block_id}: counts {block_counts} violate ratio")
            if block_counts != planned.get("counts"):
                block_ok = False
                block_detail.append(f"block {block_id}: counts differ from manifest")
    if len(file_blocks) != len(manifest_blocks):
        block_ok = False
        block_detail.append(
            f"file has {len(file_blocks)} blocks, manifest records {len(manifest_blocks)}"
        )
    _check(
        checks,
        "block integrity and ratio",
        block_ok,
        "; ".join(block_detail) if block_detail else f"{len(file_blocks)} blocks checked",
    )
    if not block_ok:
        errors.append("block integrity check failed: " + "; ".join(block_detail))

    # Strata ----------------------------------------------------------------
    file_strata_order: list[str] = []
    for row in rows:
        if row["stratum"] not in file_strata_order:
            file_strata_order.append(row["stratum"])
    manifest_strata = {row["stratum"]: row for row in manifest.get("strata", [])}
    strata_ok = len(file_strata_order) == len(manifest_strata) or not rows
    strata_detail = []
    for label in file_strata_order:
        block_counts = _ordered_counts(
            (row["arm"] for row in rows if row["stratum"] == label), arms
        )
        recorded = manifest_strata.get(label)
        if recorded is None:
            strata_ok = False
            strata_detail.append(f"stratum {label!r} absent from manifest")
        elif block_counts != recorded.get("counts"):
            strata_ok = False
            strata_detail.append(f"stratum {label!r}: counts differ")
    _check(
        checks,
        "stratum counts",
        strata_ok,
        "; ".join(strata_detail)
        if strata_detail
        else f"{len(file_strata_order)} strata checked",
    )
    if not strata_ok:
        errors.append("stratum count check failed: " + "; ".join(strata_detail))

    # Balance ---------------------------------------------------------------
    table = []
    for label in file_strata_order:
        table.append(
            [
                sum(1 for row in rows if row["stratum"] == label and row["arm"] == arm)
                for arm in arms
            ]
        )
    if table and all(sum(row) > 0 for row in table):
        recomputed = chi_square_independence(table)
        balance = manifest.get("balance", {})
        stat_ok = abs(float(recomputed["statistic"]) - float(balance.get("statistic", 0))) <= 1e-9
        p_ok = abs(float(recomputed["p_value"]) - float(balance.get("p_value", 0))) <= 1e-9
        _check(
            checks,
            "chi-square recomputation",
            stat_ok and p_ok,
            f"stat {float(recomputed['statistic']):.6f}, p {float(recomputed['p_value']):.6f}",
        )
        if not (stat_ok and p_ok):
            errors.append("chi-square recomputation differs from the manifest")

    # Minimization factor balance ------------------------------------------
    factor_balance = manifest.get("factor_balance") or []
    if factor_balance:
        factor_ok = True
        factor_detail = []
        for entry in factor_balance:
            factor = entry["factor"]
            level = entry["level"]
            if factor not in columns:
                factor_ok = False
                factor_detail.append(f"column {factor!r} absent")
                continue
            counts_recomputed = _ordered_counts(
                (row["arm"] for row in rows if row["raw"].get(factor) == level), arms
            )
            if counts_recomputed != entry.get("counts"):
                factor_ok = False
                factor_detail.append(f"{factor}={level}: counts differ")
        _check(
            checks,
            "factor marginal balance",
            factor_ok,
            "; ".join(factor_detail) if factor_detail else f"{len(factor_balance)} cells checked",
        )
        if not factor_ok:
            errors.append("factor balance check failed: " + "; ".join(factor_detail))

    return {
        "ok": all(check["ok"] for check in checks),
        "checks": checks,
        "errors": errors,
        "actual_sha256": actual_hash,
        "expected_sha256": expected_hash,
    }
