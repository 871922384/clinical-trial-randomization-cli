"""Simple and permuted-block allocation sequence generation."""

from __future__ import annotations

import itertools
from dataclasses import dataclass
from typing import Sequence

from .errors import ClinicalRandError
from .parsing import ArmSpec, StratumSpec, normalize_seed
from .rng import Sha256DRBG


@dataclass
class GenerationResult:
    engine: str
    columns: list[str]
    rows: list[dict[str, str | int]]
    summary: dict
    parameters: dict


def ratio_text(arms: Sequence[ArmSpec]) -> str:
    return ",".join(f"{name}:{weight}" for name, weight in arms)


def arm_names(arms: Sequence[ArmSpec]) -> list[str]:
    return [name for name, _ in arms]


def total_weight(arms: Sequence[ArmSpec]) -> int:
    return sum(weight for _, weight in arms)


def default_block_sizes(arms: Sequence[ArmSpec]) -> list[int]:
    """Two allocations per arm in the smallest symmetric block."""
    return [2 * total_weight(arms)]


def _validate_block_sizes(arms: Sequence[ArmSpec], sizes: Sequence[int]) -> None:
    total = total_weight(arms)
    for size in sizes:
        if size % total != 0:
            multiples = [total * multiple for multiple in range(1, 5)]
            raise ClinicalRandError(
                f"block size {size} is not a multiple of the arm weight sum {total}; "
                f"use one of {multiples} or a larger multiple"
            )


def _reachable_sums(sizes: Sequence[int], target: int) -> list[bool]:
    reachable = [False] * (target + 1)
    reachable[0] = True
    for value in range(1, target + 1):
        for size in sizes:
            if size <= value and reachable[value - size]:
                reachable[value] = True
                break
    return reachable


def _block_size_sequence(
    drbg: Sha256DRBG, sizes: Sequence[int], target: int, reachable: Sequence[bool]
) -> list[int]:
    if len(sizes) == 1:
        if target % sizes[0] != 0:
            raise ClinicalRandError(
                f"sample size {target} is not divisible by block size {sizes[0]}"
            )
        return [sizes[0]] * (target // sizes[0])
    sequence: list[int] = []
    remaining = target
    previous: int | None = None
    while remaining > 0:
        candidates = [
            size
            for size in sizes
            if size <= remaining and reachable[remaining - size]
        ]
        if not candidates:
            raise ClinicalRandError(
                f"cannot fill a stratum of {target} allocations with block sizes {list(sizes)}"
            )
        if previous is not None and len(candidates) > 1:
            without_previous = [size for size in candidates if size != previous]
            if without_previous:
                candidates = without_previous
        chosen = drbg.choice(candidates)
        sequence.append(chosen)
        remaining -= chosen
        previous = chosen
    return sequence


def _stratum_keys(strata: Sequence[StratumSpec]) -> list[tuple[str, dict[str, str]]]:
    if not strata:
        return [("", {})]
    names = [name for name, _ in strata]
    levels = [levels for _, levels in strata]
    keys: list[tuple[str, dict[str, str]]] = []
    for combination in itertools.product(*levels):
        factors = dict(zip(names, combination))
        key = "|".join(f"{name}={value}" for name, value in factors.items())
        keys.append((key, factors))
    return keys


def _empty_arm_counts(arms: Sequence[ArmSpec]) -> dict[str, int]:
    return {name: 0 for name, _ in arms}


def generate_permuted_block(
    arms: Sequence[ArmSpec],
    n: int,
    *,
    block_sizes: Sequence[int] | None = None,
    strata: Sequence[StratumSpec] = (),
    seed: str | int,
) -> GenerationResult:
    """Generate a stratified permuted-block allocation schedule.

    With ``strata`` supplied, ``n`` is the number of allocations *per stratum*.
    """
    if n <= 0:
        raise ClinicalRandError("sample size must be positive")
    sizes = list(block_sizes) if block_sizes else default_block_sizes(arms)
    _validate_block_sizes(arms, sizes)
    seed_text = normalize_seed(seed)
    total = total_weight(arms)
    reachable = _reachable_sums(sizes, n)
    if n > 0 and not reachable[n]:
        raise ClinicalRandError(
            f"sample size {n} cannot be formed from block sizes {sizes}"
        )

    factor_names = [name for name, _ in strata]
    columns = ["sequence"] + factor_names + [
        "stratum",
        "block",
        "position_in_block",
        "envelope",
        "arm",
    ]
    rows: list[dict[str, str | int]] = []
    sequence = 0
    by_arm = _empty_arm_counts(arms)
    by_stratum: dict[str, dict] = {}

    for stratum_key, factor_values in _stratum_keys(strata):
        personalization = (
            "permuted-block|"
            + ratio_text(arms)
            + "|"
            + ",".join(str(size) for size in sizes)
            + "|"
            + stratum_key
        )
        drbg = Sha256DRBG(seed_text, personalization)
        blocks = _block_size_sequence(drbg, sizes, n, reachable)
        stratum_counts = _empty_arm_counts(arms)
        block_number = 0
        for block_size in blocks:
            block_number += 1
            labels: list[str] = []
            for name, weight in arms:
                labels.extend([name] * (weight * block_size // total))
            if len(labels) != block_size:
                raise AssertionError("block construction produced the wrong size")
            drbg.shuffle(labels)
            for position, arm in enumerate(labels, start=1):
                sequence += 1
                envelope = sequence
                rows.append(
                    {
                        "sequence": sequence,
                        **{name: factor_values.get(name, "") for name in factor_names},
                        "stratum": stratum_key,
                        "block": block_number,
                        "position_in_block": position,
                        "envelope": envelope,
                        "arm": arm,
                    }
                )
                by_arm[arm] += 1
                stratum_counts[arm] += 1
        by_stratum[stratum_key or "(all)"] = {
            "allocations": n,
            "blocks": len(blocks),
            "block_sizes": blocks,
            "by_arm": stratum_counts,
        }

    summary = {
        "total": len(rows),
        "by_arm": by_arm,
        "by_stratum": by_stratum,
        "strata_count": len(by_stratum),
        "block_sizes": sizes,
    }
    parameters = {
        "arms": [{"name": name, "weight": weight} for name, weight in arms],
        "ratio": ratio_text(arms),
        "n_per_stratum": n,
        "block_sizes": sizes,
        "strata": [{"name": name, "levels": list(levels)} for name, levels in strata],
    }
    return GenerationResult("permuted-block", columns, rows, summary, parameters)


def generate_simple(
    arms: Sequence[ArmSpec],
    n: int,
    *,
    seed: str | int,
) -> GenerationResult:
    """Generate a complete (simple) randomization sequence."""
    if n <= 0:
        raise ClinicalRandError("sample size must be positive")
    seed_text = normalize_seed(seed)
    weights = [weight for _, weight in arms]
    names = arm_names(arms)
    drbg = Sha256DRBG(seed_text, "simple|" + ratio_text(arms))
    rows: list[dict[str, str | int]] = []
    by_arm = _empty_arm_counts(arms)
    for sequence in range(1, n + 1):
        arm = names[drbg.weighted_choice(weights)]
        rows.append({"sequence": sequence, "envelope": sequence, "arm": arm})
        by_arm[arm] += 1
    proportions = [weight / total_weight(arms) for weight in weights]
    summary = {
        "total": n,
        "by_arm": by_arm,
        "expected_proportions": dict(zip(names, proportions)),
        "expected_counts": {
            name: n * proportion for name, proportion in zip(names, proportions)
        },
        "allocation_test": None,
    }
    parameters = {
        "arms": [{"name": name, "weight": weight} for name, weight in arms],
        "ratio": ratio_text(arms),
        "n": n,
    }
    return GenerationResult("simple", ["sequence", "envelope", "arm"], rows, summary, parameters)
