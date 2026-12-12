"""Covariate balance checking with Austin (2009) standardized differences."""

from __future__ import annotations

import math
from typing import Any, Iterable, Sequence

from .errors import ClinicalRandError
from .parsing import parse_float
from .stats import chi2_independence, mean, sample_variance, smd_binary, smd_continuous


def _nonmissing(value: Any) -> bool:
    return value is not None and str(value).strip() != ""


def _arm_names(records: Sequence[dict[str, Any]], arm_col: str) -> list[str]:
    arms = sorted(
        {
            str(record.get(arm_col, "")).strip()
            for record in records
            if _nonmissing(record.get(arm_col))
        }
    )
    if len(arms) < 2:
        raise ClinicalRandError(
            f"column {arm_col!r} must contain at least two non-empty arm labels"
        )
    return arms


def _comparison_pairs(
    arms: Sequence[str], reference: str | None
) -> list[tuple[str, str, bool]]:
    """Return (arm, comparator label, comparator_is_reference) tuples."""
    if reference is not None:
        if reference not in arms:
            raise ClinicalRandError(
                f"reference arm {reference!r} is not present; choose one of {list(arms)}"
            )
        return [(arm, reference, True) for arm in arms if arm != reference]
    if len(arms) == 2:
        return [(arms[0], arms[1], False), (arms[1], arms[0], False)]
    return [(arm, "rest", False) for arm in arms]


def _groups(
    records: Sequence[dict[str, Any]],
    arm_col: str,
    arm: str,
    comparator: str,
    comparator_is_reference: bool,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    group_a = [record for record in records if str(record.get(arm_col, "")).strip() == arm]
    if comparator_is_reference:
        group_b = [
            record
            for record in records
            if str(record.get(arm_col, "")).strip() == comparator
        ]
    else:
        group_b = [
            record
            for record in records
            if str(record.get(arm_col, "")).strip() != arm
        ]
    return group_a, group_b


def _continuous_block(
    records: Sequence[dict[str, Any]],
    arm_col: str,
    name: str,
    arms: Sequence[str],
    pairs: Sequence[tuple[str, str, bool]],
    threshold: float,
) -> dict:
    values_by_arm: dict[str, list[float]] = {arm: [] for arm in arms}
    missing = 0
    for index, record in enumerate(records, start=1):
        arm = str(record.get(arm_col, "")).strip()
        raw = record.get(name)
        if not _nonmissing(raw):
            missing += 1
            continue
        values_by_arm[arm].append(parse_float(raw, field=name, record=index))

    by_arm: dict[str, dict] = {}
    for arm in arms:
        values = values_by_arm[arm]
        if values:
            by_arm[arm] = {
                "n": len(values),
                "mean": mean(values),
                "sd": sample_variance(values) ** 0.5 if len(values) >= 2 else None,
            }
        else:
            by_arm[arm] = {"n": 0, "mean": None, "sd": None}

    comparisons: list[dict] = []
    for arm, comparator, is_reference in pairs:
        group_a, group_b = _groups(records, arm_col, arm, comparator, is_reference)
        values_a = [
            parse_float(record[name], field=name)
            for record in group_a
            if _nonmissing(record.get(name))
        ]
        values_b = [
            parse_float(record[name], field=name)
            for record in group_b
            if _nonmissing(record.get(name))
        ]
        if len(values_a) >= 2 and len(values_b) >= 2:
            smd = smd_continuous(
                mean(values_a),
                sample_variance(values_a),
                mean(values_b),
                sample_variance(values_b),
            )
        else:
            smd = None
        comparisons.append(
            {
                "arm": arm,
                "comparator": comparator,
                "smd": smd,
                "n_arm": len(values_a),
                "n_comparator": len(values_b),
            }
        )

    finite = [
        abs(item["smd"]) for item in comparisons if item["smd"] is not None and math.isfinite(item["smd"])
    ]
    infinite = any(
        item["smd"] is not None and math.isinf(item["smd"]) for item in comparisons
    )
    max_abs = max(finite) if finite else (math.inf if infinite else None)
    return {
        "name": name,
        "kind": "continuous",
        "n_used": sum(len(values) for values in values_by_arm.values()),
        "n_missing": missing,
        "by_arm": by_arm,
        "comparisons": comparisons,
        "max_abs_smd": max_abs,
        "over_threshold": bool(max_abs is not None and max_abs > threshold),
    }


def _categorical_block(
    records: Sequence[dict[str, Any]],
    arm_col: str,
    name: str,
    arms: Sequence[str],
    pairs: Sequence[tuple[str, str, bool]],
    threshold: float,
) -> dict:
    levels = sorted(
        {
            str(record.get(name, "")).strip()
            for record in records
            if _nonmissing(record.get(name))
        }
    )
    if not levels:
        raise ClinicalRandError(f"categorical covariate {name!r} has no observed levels")

    counts: dict[str, dict[str, int]] = {
        arm: {level: 0 for level in levels} for arm in arms
    }
    missing = 0
    for record in records:
        arm = str(record.get(arm_col, "")).strip()
        raw = record.get(name)
        if not _nonmissing(raw):
            missing += 1
            continue
        level = str(raw).strip()
        if level not in counts[arm]:
            counts[arm][level] = 0
        counts[arm][level] += 1

    by_arm: dict[str, dict] = {}
    for arm in arms:
        total = sum(counts[arm].values())
        by_arm[arm] = {
            "n": total,
            "counts": dict(counts[arm]),
            "proportions": {
                level: (counts[arm][level] / total if total else None) for level in levels
            },
        }

    comparisons: list[dict] = []
    for arm, comparator, is_reference in pairs:
        group_a, group_b = _groups(records, arm_col, arm, comparator, is_reference)
        for level in levels:
            values_a = [
                str(record[name]).strip()
                for record in group_a
                if _nonmissing(record.get(name))
            ]
            values_b = [
                str(record[name]).strip()
                for record in group_b
                if _nonmissing(record.get(name))
            ]
            p_a = p_b = None
            if not values_a or not values_b:
                smd = None
            else:
                p_a = sum(value == level for value in values_a) / len(values_a)
                p_b = sum(value == level for value in values_b) / len(values_b)
                smd = smd_binary(p_a, p_b)
            comparisons.append(
                {
                    "arm": arm,
                    "comparator": comparator,
                    "level": level,
                    "smd": smd,
                    "proportion_arm": p_a if values_a and values_b else None,
                    "proportion_comparator": p_b if values_a and values_b else None,
                }
            )

    table = [
        [counts[arm][level] for arm in arms]
        for level in levels
    ]
    chi2 = chi2_independence(table)
    finite = [
        abs(item["smd"]) for item in comparisons if item["smd"] is not None and math.isfinite(item["smd"])
    ]
    infinite = any(
        item["smd"] is not None and math.isinf(item["smd"]) for item in comparisons
    )
    max_abs = max(finite) if finite else (math.inf if infinite else None)
    return {
        "name": name,
        "kind": "categorical",
        "levels": levels,
        "n_used": sum(item["n"] for item in by_arm.values()),
        "n_missing": missing,
        "by_arm": by_arm,
        "comparisons": comparisons,
        "chi2": chi2,
        "max_abs_smd": max_abs,
        "over_threshold": bool(max_abs is not None and max_abs > threshold),
    }


def balance_check(
    records: Sequence[dict[str, Any]],
    *,
    arm_col: str = "arm",
    continuous: Iterable[str] = (),
    categorical: Iterable[str] = (),
    reference: str | None = None,
    threshold: float = 0.10,
) -> dict:
    """Compute SMDs and categorical chi-square tests for a baseline dataset."""
    if not records:
        raise ClinicalRandError("balance-check requires at least one record")
    if threshold < 0:
        raise ClinicalRandError("threshold must be non-negative")
    continuous = list(continuous)
    categorical = list(categorical)
    if not continuous and not categorical:
        raise ClinicalRandError(
            "specify at least one continuous (--continuous) or categorical (--categorical) covariate"
        )
    overlaps = set(continuous) & set(categorical)
    if overlaps:
        raise ClinicalRandError(
            f"covariates cannot be both continuous and categorical: {sorted(overlaps)}"
        )
    available = set(records[0].keys())
    for name in [arm_col, *continuous, *categorical]:
        if name not in available:
            raise ClinicalRandError(f"column not found in input: {name!r}")
    arms = _arm_names(records, arm_col)
    pairs = _comparison_pairs(arms, reference)

    continuous_results = [
        _continuous_block(records, arm_col, name, arms, pairs, threshold)
        for name in continuous
    ]
    categorical_results = [
        _categorical_block(records, arm_col, name, arms, pairs, threshold)
        for name in categorical
    ]

    all_results = continuous_results + categorical_results
    max_values = [
        item["max_abs_smd"]
        for item in all_results
        if item["max_abs_smd"] is not None
    ]
    max_abs = max(max_values) if max_values else None
    n_over = sum(1 for item in all_results if item["over_threshold"])
    return {
        "schema": "clinical-rand-balance/1",
        "arm_column": arm_col,
        "arms": arms,
        "n": len(records),
        "reference": reference,
        "comparisons": [
            {"arm": arm, "comparator": comparator} for arm, comparator, _ in pairs
        ],
        "continuous": continuous_results,
        "categorical": categorical_results,
        "summary": {
            "threshold": threshold,
            "max_abs_smd": max_abs,
            "n_over_threshold": n_over,
            "imbalanced": n_over > 0,
            "method": "Austin 2009 standardized mean difference; categorical chi-square test of independence",
        },
    }
