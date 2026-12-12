"""Allocation algorithms for parallel-group randomized controlled trials.

Four methods are implemented, all driven by the deterministic SplitMix64
generator in :mod:`rct_rand.rng`:

* simple randomization with arbitrary integer allocation ratios;
* permuted block randomization with fixed or randomly varying block sizes;
* stratified permuted block randomization over a Cartesian product of strata;
* Pocock-Simon covariate-adaptive minimization (Biometrics, 1975).

Every method returns an :class:`AllocationResult` containing the full sequence,
per-block bookkeeping and the parameters needed by the audit layer.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Mapping, Sequence

from .rng import SplitMix64, derive_seed

__all__ = [
    "Assignment",
    "AllocationResult",
    "parse_ratio",
    "parse_strata",
    "simple",
    "permuted_block",
    "stratified_block",
    "minimize",
]


@dataclass(frozen=True)
class Assignment:
    """One allocated participant."""

    subject_id: str
    order: int
    arm: str
    stratum: str = ""
    block_id: int = 0
    block_size: int = 0
    block_position: int = 0
    factors: Mapping[str, str] = field(default_factory=dict)


@dataclass
class AllocationResult:
    """Allocation sequence plus everything the audit certificate needs."""

    algorithm: str
    arms: list[str]
    ratio: list[int]
    seed: int
    n: int
    assignments: list[Assignment]
    block_sizes: list[int] | None = None
    strata: dict[str, list[str]] | None = None
    factors: dict[str, list[str]] | None = None
    weights: dict[str, float] | None = None
    p_bias: float | None = None
    criterion: str | None = None
    blocks: list[dict] = field(default_factory=list)

    @property
    def method_label(self) -> str:
        return {
            "simple": "Simple randomization",
            "permuted_block": "Permuted block randomization",
            "stratified_block": "Stratified permuted block randomization",
            "minimization": "Pocock-Simon covariate-adaptive minimization",
        }[self.algorithm]


def _validate_arms(arms: Sequence[str]) -> list[str]:
    cleaned = [arm.strip() for arm in arms]
    if len(cleaned) < 2:
        raise ValueError("at least two arms are required")
    if any(not arm for arm in cleaned):
        raise ValueError("arm labels must be non-empty")
    if len(set(cleaned)) != len(cleaned):
        raise ValueError("arm labels must be unique")
    return cleaned


def parse_ratio(text: str, n_arms: int) -> list[int]:
    """Parse ``"2:1"`` into ``[2, 1]`` and validate against the arm count."""
    parts = [part.strip() for part in str(text).split(":")]
    if len(parts) != n_arms:
        raise ValueError(
            f"allocation ratio {text!r} has {len(parts)} components; expected {n_arms}"
        )
    try:
        ratio = [int(part) for part in parts]
    except ValueError as exc:
        raise ValueError(f"allocation ratio {text!r} must contain integers") from exc
    if any(value <= 0 for value in ratio):
        raise ValueError("allocation ratio components must be positive integers")
    return ratio


def parse_strata(text: str) -> dict[str, list[str]]:
    """Parse ``"center=C1,C2;risk=low,high"`` into an ordered mapping."""
    strata: dict[str, list[str]] = {}
    for chunk in str(text).split(";"):
        chunk = chunk.strip()
        if not chunk:
            continue
        if "=" not in chunk:
            raise ValueError(f"stratum definition {chunk!r} must look like name=level1,level2")
        name, raw_levels = chunk.split("=", 1)
        name = name.strip()
        levels = [level.strip() for level in raw_levels.split(",") if level.strip()]
        if not name:
            raise ValueError("stratum factor names must be non-empty")
        if len(levels) < 2:
            raise ValueError(f"stratum {name!r} needs at least two levels")
        if len(set(levels)) != len(levels):
            raise ValueError(f"stratum {name!r} has duplicate levels")
        if name in strata:
            raise ValueError(f"stratum {name!r} is defined twice")
        strata[name] = levels
    if not strata:
        raise ValueError("at least one stratification factor is required")
    return strata


def _validate_ratio(ratio: Sequence[int], n_arms: int) -> list[int]:
    if len(ratio) != n_arms:
        raise ValueError(f"ratio must have {n_arms} components")
    if any(int(value) <= 0 for value in ratio):
        raise ValueError("ratio components must be positive integers")
    return [int(value) for value in ratio]


def _validate_block_sizes(block_sizes: Iterable[int], total: int) -> list[int]:
    sizes = [int(size) for size in block_sizes]
    if not sizes:
        raise ValueError("at least one block size is required")
    if any(size <= 0 for size in sizes):
        raise ValueError("block sizes must be positive")
    bad = [size for size in sizes if size % total != 0]
    if bad:
        raise ValueError(
            "each block size must be divisible by the allocation ratio total "
            f"({total}); invalid: {bad}"
        )
    return sizes


def _choose_block_size(
    rng: SplitMix64, sizes: Sequence[int], previous: int | None
) -> int:
    if len(sizes) == 1:
        return sizes[0]
    candidates = [size for size in sizes if size != previous] or list(sizes)
    if len(candidates) == 1:
        return candidates[0]
    return candidates[rng.randbelow(len(candidates))]


def _block_allocations(
    n: int,
    arms: Sequence[str],
    ratio: Sequence[int],
    block_sizes: Sequence[int],
    rng: SplitMix64,
    stratum: str,
    first_block_id: int,
) -> tuple[list[dict], list[dict]]:
    """Build one stratum's sequence; returns (rows, block bookkeeping)."""
    total = sum(ratio)
    rows: list[dict] = []
    blocks: list[dict] = []
    block_id = first_block_id
    previous_size: int | None = None

    while len(rows) < n:
        size = _choose_block_size(rng, block_sizes, previous_size)
        previous_size = size
        labels: list[str] = []
        for arm, share in zip(arms, ratio):
            labels.extend([arm] * (size * share // total))
        rng.shuffle(labels)

        allocated = 0
        for position, arm in enumerate(labels, start=1):
            if len(rows) >= n:
                break
            allocated += 1
            rows.append(
                {
                    "arm": arm,
                    "stratum": stratum,
                    "block_id": block_id,
                    "block_size": size,
                    "block_position": position,
                }
            )
        counts = {arm: 0 for arm in arms}
        for row in rows:
            if row["block_id"] == block_id:
                counts[row["arm"]] += 1
        complete = allocated == size
        exact = complete and all(
            counts[arm] * total == size * share for arm, share in zip(arms, ratio)
        )
        blocks.append(
            {
                "block_id": block_id,
                "stratum": stratum,
                "planned_size": size,
                "allocated": allocated,
                "counts": counts,
                "complete": complete,
                "exact_ratio": exact,
            }
        )
        block_id += 1

    return rows, blocks


def simple(
    n: int,
    arms: Sequence[str] = ("A", "B"),
    ratio: Sequence[int] = (1, 1),
    seed: int = 20260101,
    *,
    subject_prefix: str = "S",
) -> AllocationResult:
    """Independent allocation per participant with probabilities ``ratio/sum``."""
    arm_list = _validate_arms(arms)
    ratio_list = _validate_ratio(ratio, len(arm_list))
    if n < 0:
        raise ValueError("n must be non-negative")
    total = sum(ratio_list)
    rng = SplitMix64(seed)
    thresholds: list[int] = []
    running = 0
    for share in ratio_list:
        running += share
        thresholds.append(running)

    assignments: list[Assignment] = []
    for order in range(1, n + 1):
        draw = rng.randbelow(total)
        arm = arm_list[-1]
        for candidate, threshold in zip(arm_list, thresholds):
            if draw < threshold:
                arm = candidate
                break
        assignments.append(
            Assignment(subject_id=f"{subject_prefix}{order:05d}", order=order, arm=arm)
        )

    return AllocationResult(
        algorithm="simple",
        arms=arm_list,
        ratio=ratio_list,
        seed=seed,
        n=n,
        assignments=assignments,
    )


def permuted_block(
    n: int,
    arms: Sequence[str] = ("A", "B"),
    ratio: Sequence[int] = (1, 1),
    block_sizes: Sequence[int] = (4, 6, 8),
    seed: int = 20260101,
    *,
    subject_prefix: str = "S",
) -> AllocationResult:
    """Permuted blocks with fixed or randomly varying block lengths.

    Every complete block contains exactly ``ratio[i] * size / sum(ratio)``
    participants in arm ``i``. The final block is truncated when ``n`` is not a
    multiple of its length and is marked incomplete in the manifest.
    """
    arm_list = _validate_arms(arms)
    ratio_list = _validate_ratio(ratio, len(arm_list))
    if n < 0:
        raise ValueError("n must be non-negative")
    sizes = _validate_block_sizes(block_sizes, sum(ratio_list))
    rng = SplitMix64(seed)
    rows, blocks = _block_allocations(n, arm_list, ratio_list, sizes, rng, "", 1)

    assignments = [
        Assignment(
            subject_id=f"{subject_prefix}{index:05d}",
            order=index,
            arm=row["arm"],
            block_id=row["block_id"],
            block_size=row["block_size"],
            block_position=row["block_position"],
        )
        for index, row in enumerate(rows, start=1)
    ]
    return AllocationResult(
        algorithm="permuted_block",
        arms=arm_list,
        ratio=ratio_list,
        seed=seed,
        n=n,
        assignments=assignments,
        block_sizes=sizes,
        blocks=blocks,
    )


def stratified_block(
    strata: Mapping[str, Sequence[str]],
    n_per_stratum: int,
    arms: Sequence[str] = ("A", "B"),
    ratio: Sequence[int] = (1, 1),
    block_sizes: Sequence[int] = (4, 6),
    seed: int = 20260101,
    *,
    subject_prefix: str = "S",
) -> AllocationResult:
    """Independent permuted-block lists for every Cartesian stratum.

    Subject identifiers are global and never collide. Strata are visited in the
    order given by ``strata`` and by the level order inside each factor.
    """
    arm_list = _validate_arms(arms)
    ratio_list = _validate_ratio(ratio, len(arm_list))
    sizes = _validate_block_sizes(block_sizes, sum(ratio_list))
    if n_per_stratum < 0:
        raise ValueError("n_per_stratum must be non-negative")
    if not strata:
        raise ValueError("at least one stratifying factor is required")

    factor_names = list(strata)
    factor_levels: list[list[str]] = []
    for name in factor_names:
        levels = [str(level).strip() for level in strata[name]]
        if len(levels) < 2 or any(not level for level in levels):
            raise ValueError(f"stratum {name!r} needs at least two non-empty levels")
        if len(set(levels)) != len(levels):
            raise ValueError(f"stratum {name!r} has duplicate levels")
        factor_levels.append(levels)

    combos: list[tuple[str, ...]] = [()]
    for levels in factor_levels:
        combos = [prefix + (level,) for prefix in combos for level in levels]

    assignments: list[Assignment] = []
    blocks: list[dict] = []
    next_block = 1
    for combo in combos:
        label = "; ".join(f"{name}={level}" for name, level in zip(factor_names, combo))
        sub_seed = derive_seed(seed, "stratum", *combo)
        rng = SplitMix64(sub_seed)
        rows, stratum_blocks = _block_allocations(
            n_per_stratum, arm_list, ratio_list, sizes, rng, label, next_block
        )
        for block in stratum_blocks:
            block["stratum_seed"] = sub_seed
        blocks.extend(stratum_blocks)
        next_block += len(stratum_blocks)
        for row in rows:
            assignments.append(
                Assignment(
                    subject_id="",
                    order=0,
                    arm=row["arm"],
                    stratum=label,
                    block_id=row["block_id"],
                    block_size=row["block_size"],
                    block_position=row["block_position"],
                )
            )

    final: list[Assignment] = []
    for index, assignment in enumerate(assignments, start=1):
        final.append(
            Assignment(
                subject_id=f"{subject_prefix}{index:05d}",
                order=index,
                arm=assignment.arm,
                stratum=assignment.stratum,
                block_id=assignment.block_id,
                block_size=assignment.block_size,
                block_position=assignment.block_position,
            )
        )

    return AllocationResult(
        algorithm="stratified_block",
        arms=arm_list,
        ratio=ratio_list,
        seed=seed,
        n=len(final),
        assignments=final,
        block_sizes=sizes,
        strata={name: list(levels) for name, levels in zip(factor_names, factor_levels)},
        blocks=blocks,
    )


def minimize(
    rows: Sequence[Mapping[str, str]],
    factors: Sequence[str],
    arms: Sequence[str] = ("A", "B"),
    ratio: Sequence[int] = (1, 1),
    p_bias: float = 0.75,
    seed: int = 20260101,
    criterion: str = "range",
    weights: Mapping[str, float] | None = None,
    *,
    subject_prefix: str = "S",
) -> AllocationResult:
    """Pocock-Simon minimization over discrete prognostic factors.

    For each participant the method scores every arm by the weighted marginal
    imbalance that would result from allocating that participant to the arm.
    With probability ``p_bias`` the least imbalanced arm is used; otherwise one
    of the remaining arms is chosen uniformly (biased-coin allocation).
    Imbalance is measured on counts normalised by the allocation ratio.
    """
    arm_list = _validate_arms(arms)
    ratio_list = _validate_ratio(ratio, len(arm_list))
    if not (0.5 < p_bias <= 1.0):
        raise ValueError("p_bias must lie in (0.5, 1.0]")
    if criterion not in {"range", "variance"}:
        raise ValueError("criterion must be 'range' or 'variance'")
    factor_names = [str(name).strip() for name in factors]
    if not factor_names or any(not name for name in factor_names):
        raise ValueError("at least one prognostic factor is required")
    if len(set(factor_names)) != len(factor_names):
        raise ValueError("factor names must be unique")

    weight_map: dict[str, float] = {}
    for name in factor_names:
        value = 1.0 if weights is None else float(weights.get(name, 1.0))
        if value <= 0:
            raise ValueError(f"weight for factor {name!r} must be positive")
        weight_map[name] = value

    levels: dict[str, list[str]] = {name: [] for name in factor_names}
    for index, row in enumerate(rows, start=1):
        for name in factor_names:
            if name not in row or str(row[name]).strip() == "":
                raise ValueError(f"row {index} is missing factor {name!r}")
            value = str(row[name]).strip()
            if value not in levels[name]:
                levels[name].append(value)

    counts: dict[str, dict[str, dict[str, int]]] = {
        name: {level: {arm: 0 for arm in arm_list} for level in levels[name]}
        for name in factor_names
    }

    rng = SplitMix64(seed)
    assignments: list[Assignment] = []
    for index, row in enumerate(rows, start=1):
        scores: dict[str, float] = {}
        for candidate in arm_list:
            total_score = 0.0
            for name in factor_names:
                level = str(row[name]).strip()
                normalised: list[float] = []
                for arm, share in zip(arm_list, ratio_list):
                    count = counts[name][level][arm] + (1 if arm == candidate else 0)
                    normalised.append(count / share)
                if criterion == "range":
                    spread = max(normalised) - min(normalised)
                else:
                    mean = sum(normalised) / len(normalised)
                    spread = sum((value - mean) ** 2 for value in normalised) / len(
                        normalised
                    )
                total_score += weight_map[name] * spread
            scores[candidate] = total_score

        best_score = min(scores.values())
        best = [arm for arm in arm_list if scores[arm] == best_score]
        others = [arm for arm in arm_list if arm not in best]
        if rng.random() < p_bias or not others:
            arm = best[rng.randbelow(len(best))]
        else:
            arm = others[rng.randbelow(len(others))]

        counts_copy = {name: str(row[name]).strip() for name in factor_names}
        for name in factor_names:
            counts[name][counts_copy[name]][arm] += 1
        assignments.append(
            Assignment(
                subject_id=f"{subject_prefix}{index:05d}",
                order=index,
                arm=arm,
                factors=counts_copy,
            )
        )

    return AllocationResult(
        algorithm="minimization",
        arms=arm_list,
        ratio=ratio_list,
        seed=seed,
        n=len(assignments),
        assignments=assignments,
        factors=levels,
        weights=weight_map,
        p_bias=p_bias,
        criterion=criterion,
    )
