"""Pocock-Simon (1975) covariate-adaptive minimization."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

from .engines import GenerationResult, arm_names, ratio_text
from .errors import ClinicalRandError
from .parsing import ArmSpec, normalize_seed
from .rng import Sha256DRBG

_METRICS = ("range", "variance")


def _check_metric(metric: str) -> str:
    if metric not in _METRICS:
        raise ClinicalRandError(
            f"unknown imbalance metric {metric!r}; choose 'range' or 'variance'"
        )
    return metric


def imbalance_numerator(counts: Mapping[str, int], metric: str) -> int:
    """Integer imbalance score used for exact, platform-stable comparisons.

    ``range`` is ``max - min``.  ``variance`` is the population variance
    multiplied by ``k**2``, which is an integer and preserves the ordering.
    """
    metric = _check_metric(metric)
    values = list(counts.values())
    if not values:
        raise ClinicalRandError("imbalance score requires at least one arm count")
    if any(value < 0 for value in values):
        raise ClinicalRandError("arm counts must be non-negative")
    if metric == "range":
        return max(values) - min(values)
    total = sum(values)
    k = len(values)
    return sum((value * k - total) ** 2 for value in values)


def imbalance_score(counts: Mapping[str, int], metric: str) -> float:
    """Human-readable imbalance score (range, or population variance)."""
    metric = _check_metric(metric)
    numerator = imbalance_numerator(counts, metric)
    if metric == "range":
        return float(numerator)
    k = len(counts)
    return numerator / (k * k)


def candidate_score(
    counts: Mapping[str, int], arm: str, metric: str
) -> float:
    """Score after hypothetically assigning one participant to ``arm``."""
    if arm not in counts:
        raise ClinicalRandError(f"unknown arm in counts: {arm!r}")
    hypothetical = dict(counts)
    hypothetical[arm] += 1
    return imbalance_score(hypothetical, metric)


def candidate_numerator(
    counts: Mapping[str, int], arm: str, metric: str
) -> int:
    if arm not in counts:
        raise ClinicalRandError(f"unknown arm in counts: {arm!r}")
    hypothetical = dict(counts)
    hypothetical[arm] += 1
    return imbalance_numerator(hypothetical, metric)


@dataclass
class MinimizationResult(GenerationResult):
    log: list[dict] = field(default_factory=list)
    balance: dict = field(default_factory=dict)


def _discover_levels(records: Sequence[Mapping[str, Any]], factor: str) -> list[str]:
    levels = {
        str(record.get(factor, "")).strip()
        for record in records
        if record.get(factor) is not None and str(record.get(factor)).strip() != ""
    }
    return sorted(levels)


def _score_for_participant(
    counts: dict[str, dict[str, dict[str, int]]],
    factors: Sequence[str],
    participant: Mapping[str, Any],
    arm: str,
    metric: str,
    arms: Sequence[str],
) -> int:
    total = 0
    for factor in factors:
        level = str(participant[factor]).strip()
        factor_counts = counts.setdefault(factor, {}).setdefault(
            level, {existing_arm: 0 for existing_arm in arms}
        )
        total += candidate_numerator(factor_counts, arm, metric)
    return total


def _display_score(numerator: int, metric: str, arm_count: int) -> float:
    return float(numerator) if metric == "range" else numerator / (arm_count * arm_count)


def run_minimization(
    records: Sequence[Mapping[str, Any]],
    *,
    arms: Sequence[ArmSpec],
    factors: Sequence[str],
    seed: str | int,
    id_col: str = "participant_id",
    metric: str = "range",
    p_bias: float = 0.75,
) -> MinimizationResult:
    """Allocate enrolled participants sequentially by minimizing imbalance."""
    _check_metric(metric)
    if not records:
        raise ClinicalRandError("minimization input contains no participants")
    if not factors:
        raise ClinicalRandError("at least one prognostic factor is required")
    if len(set(factors)) != len(factors):
        raise ClinicalRandError("duplicate prognostic factor")
    if not 0.5 <= p_bias <= 1.0:
        raise ClinicalRandError("p_bias must lie between 0.5 and 1.0")
    weights = {weight for _, weight in arms}
    if len(weights) != 1:
        raise ClinicalRandError(
            "minimization allocates equally; use equal arm weights such as A:1,B:1"
        )
    names = arm_names(arms)
    if len(names) < 2:
        raise ClinicalRandError("minimization requires at least two arms")
    for factor in factors:
        if factor not in records[0]:
            raise ClinicalRandError(f"prognostic factor column not found: {factor!r}")
    if id_col not in records[0]:
        raise ClinicalRandError(f"participant id column not found: {id_col!r}")

    for index, record in enumerate(records, start=1):
        if record.get(id_col) is None or not str(record.get(id_col)).strip():
            raise ClinicalRandError(f"record {index} has an empty {id_col!r}")
        for factor in factors:
            if record.get(factor) is None or not str(record.get(factor)).strip():
                raise ClinicalRandError(
                    f"record {index} has an empty prognostic factor {factor!r}"
                )

    levels = {factor: _discover_levels(records, factor) for factor in factors}
    counts: dict[str, dict[str, dict[str, int]]] = {
        factor: {level: {arm: 0 for arm in names} for level in levels[factor]}
        for factor in factors
    }

    seed_text = normalize_seed(seed)
    personalization = (
        "minimization|"
        + ratio_text(arms)
        + "|"
        + metric
        + "|"
        + f"{p_bias:.6f}"
        + "|"
        + ",".join(factors)
    )
    drbg = Sha256DRBG(seed_text, personalization)
    biased_threshold = int(round(p_bias * 1_000_000))
    by_arm = {arm: 0 for arm in names}
    log: list[dict] = []

    for sequence, record in enumerate(records, start=1):
        participant = {
            factor: str(record[factor]).strip() for factor in factors
        }
        numerators = {
            arm: _score_for_participant(
                counts, factors, participant, arm, metric, names
            )
            for arm in names
        }
        best_value = min(numerators.values())
        tied = [arm for arm in names if numerators[arm] == best_value]
        best = drbg.choice(tied)
        coin = "not-applicable"
        if p_bias >= 1.0:
            chosen = best
            selection = "best"
        else:
            coin = "best" if drbg.randbelow(1_000_000) < biased_threshold else "random"
            if coin == "best":
                chosen = best
                selection = "best"
            else:
                alternatives = [arm for arm in names if arm != best]
                chosen = drbg.choice(alternatives)
                selection = "biased-coin"

        for factor in factors:
            counts[factor][participant[factor]][chosen] += 1
        by_arm[chosen] += 1

        log.append(
            {
                "sequence": sequence,
                "participant_id": str(record[id_col]).strip(),
                **participant,
                "arm": chosen,
                "metric": metric,
                "score_best": _display_score(best_value, metric, len(names)),
                "score_chosen": _display_score(numerators[chosen], metric, len(names)),
                "tie_count": len(tied),
                "selection": selection,
                "coin": coin,
            }
        )

    balance: dict[str, dict[str, dict]] = {}
    max_level_score = 0.0
    for factor in factors:
        balance[factor] = {}
        for level in levels[factor]:
            level_counts = counts[factor][level]
            score = imbalance_score(level_counts, metric)
            max_level_score = max(max_level_score, score)
            total = sum(level_counts.values())
            balance[factor][level] = {
                "counts": dict(level_counts),
                "total": total,
                "score": score,
                "proportions": {
                    arm: (level_counts[arm] / total if total else None)
                    for arm in names
                },
            }

    columns = [
        "sequence",
        id_col,
        *factors,
        "arm",
        "metric",
        "score_best",
        "score_chosen",
        "tie_count",
        "selection",
        "coin",
    ]
    summary = {
        "total": len(log),
        "by_arm": by_arm,
        "metric": metric,
        "p_bias": p_bias,
        "factors": list(factors),
        "final_max_level_imbalance": max_level_score,
        "final_balance": balance,
    }
    parameters = {
        "arms": [{"name": name, "weight": weight} for name, weight in arms],
        "ratio": ratio_text(arms),
        "factors": list(factors),
        "metric": metric,
        "p_bias": p_bias,
        "id_col": id_col,
        "n": len(records),
    }
    return MinimizationResult(
        "minimization", columns, log, summary, parameters, log=log, balance=balance
    )
