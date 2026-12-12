"""Reproducible R equivalents for design review and independent checking."""

from __future__ import annotations

import hashlib
from typing import Sequence

from .errors import ClinicalRandError
from .parsing import ArmSpec, StratumSpec


def _r_vector(values: Sequence[str]) -> str:
    return "c(" + ", ".join(f'"{value}"' for value in values) + ")"


def _seed_line(seed: str | int) -> str:
    try:
        numeric = int(str(seed))
    except ValueError:
        digest = hashlib.sha256(str(seed).encode("utf-8")).digest()
        numeric = int.from_bytes(digest[:4], "big") % (2**31 - 1)
    return f"set.seed({numeric})  # numeric projection of the clinical-rand seed"


def permuted_block_code(
    arms: Sequence[ArmSpec],
    n: int,
    *,
    block_sizes: Sequence[int],
    strata: Sequence[StratumSpec],
    seed: str | int,
) -> str:
    names = [name for name, _ in arms]
    weights = [str(weight) for _, weight in arms]
    lines = [
        "# R equivalent for design review (blockrand).",
        "# blockrand uses R's own RNG, so the exact clinical-rand sequence differs;",
        "# use this code to reproduce the design, not the byte-identical allocation list.",
        "library(blockrand)",
        _seed_line(seed),
        "",
    ]
    if strata:
        names_list = [name for name, _ in strata]
        levels_list = [levels for _, levels in strata]
        lines.append("strata <- expand.grid(")
        for name, levels in zip(names_list, levels_list):
            lines.append(f"  {name} = {_r_vector(levels)},")
        lines[-1] = lines[-1].rstrip(",")
        lines.append("  stringsAsFactors = FALSE")
        lines.append(")")
        lines.append("")
        lines.append("schedule <- do.call(rbind, lapply(seq_len(nrow(strata)), function(i) {")
        lines.append("  label <- paste(names(strata), unlist(strata[i, ]), sep = '=', collapse = '|')")
        lines.append("  blockrand::blockrand(")
        lines.append(f"    n = {n}, block.sizes = {_r_vector([str(size) for size in block_sizes])},")
        lines.append(f"    arms = {_r_vector(names)}, ratio = c({', '.join(weights)}),")
        lines.append("    stratum = label")
        lines.append("  )")
        lines.append("}))")
    else:
        lines.append("schedule <- blockrand::blockrand(")
        lines.append(f"  n = {n}, block.sizes = {_r_vector([str(size) for size in block_sizes])},")
        lines.append(f"  arms = {_r_vector(names)}, ratio = c({', '.join(weights)})")
        lines.append(")")
    lines.extend(
        [
            "",
            "# randomizeR::pbr() is an alternative implementation of permuted blocks.",
            "print(table(schedule$arm))",
            "",
        ]
    )
    return "\n".join(lines)


def simple_code(arms: Sequence[ArmSpec], n: int, *, seed: str | int) -> str:
    names = [name for name, _ in arms]
    weights = [weight for _, weight in arms]
    return "\n".join(
        [
            "# R equivalent for complete randomization.",
            _seed_line(seed),
            f"arms <- sample({_r_vector(names)}, size = {n}, replace = TRUE,",
            f"               prob = c({', '.join(str(weight) for weight in weights)}) / {sum(weights)})",
            "print(table(arms))",
            "",
        ]
    )


def minimization_code(
    factors: Sequence[str],
    arms: Sequence[str],
    *,
    seed: str | int,
    metric: str = "range",
    p_bias: float = 0.75,
) -> str:
    return "\n".join(
        [
            "# R equivalent for Pocock-Simon minimization (transparent base-R loop).",
            "# The optional 'minirand' package implements the same biased-coin principle.",
            _seed_line(seed),
            f"arms <- {_r_vector(arms)}",
            f"factors <- {_r_vector(factors)}",
            f"metric <- \"{metric}\"",
            f"p_bias <- {p_bias:g}",
            "",
            "score <- function(counts) {",
            "  if (metric == 'range') return(max(counts) - min(counts))",
            "  mean_counts <- mean(counts)",
            "  sum((counts - mean_counts)^2)",
            "}",
            "",
            "# counts[[factor]][[level]][arm] tracks allocations seen so far",
            "assign_participant <- function(participant, counts) {",
            "  totals <- sapply(arms, function(a) {",
            "    sum(sapply(factors, function(f) {",
            "      level <- participant[[f]]",
            "      hypothetical <- counts[[f]][[level]]",
            "      hypothetical[a] <- hypothetical[a] + 1",
            "      score(hypothetical)",
            "    }))",
            "  })",
            "  best <- arms[which(totals == min(totals))]",
            "  chosen <- sample(best, 1)",
            "  if (p_bias < 1 && runif(1) >= p_bias) {",
            "    chosen <- sample(setdiff(arms, chosen), 1)",
            "  }",
            "  chosen",
            "}",
            "",
            "# Apply assign_participant() sequentially to the enrolled participant data frame.",
            "",
        ]
    )


def balance_code(
    *,
    continuous: Sequence[str],
    categorical: Sequence[str],
    arm_col: str,
    input_path: str,
) -> str:
    variables = list(continuous) + list(categorical)
    return "\n".join(
        [
            "# R equivalents for the balance-check SMDs.",
            f"dat <- read.csv(\"{input_path}\", stringsAsFactors = FALSE)",
            "library(cobalt)",
            "library(tableone)",
            "",
            f"vars <- {_r_vector(variables)}",
            f"tab <- CreateTableOne(vars = vars, strata = \"{arm_col}\", data = dat)",
            "print(tab, smd = TRUE)",
            "",
            "# Austin (2009) continuous SMD",
            "smd_continuous <- function(x, g, a, b) {",
            "  xa <- x[g == a]; xb <- x[g == b]",
            "  (mean(xa) - mean(xb)) / sqrt((var(xa) + var(xb)) / 2)",
            "}",
            "",
            "# Austin (2009) binary risk-difference SMD",
            "smd_binary <- function(x, g, a, b) {",
            "  pa <- mean(x[g == a]); pb <- mean(x[g == b])",
            "  (pa - pb) / sqrt((pa * (1 - pa) + pb * (1 - pb)) / 2)",
            "}",
            "",
            "# cobalt::bal.tab(dat[vars], treat = dat[[arm_col]], s.d.denom = 'pooled')",
            "",
        ]
    )


def code_for(engine: str, **kwargs) -> str:
    if engine == "permuted-block":
        return permuted_block_code(
            kwargs["arms"],
            kwargs["n"],
            block_sizes=kwargs["block_sizes"],
            strata=kwargs.get("strata", []),
            seed=kwargs["seed"],
        )
    if engine == "simple":
        return simple_code(kwargs["arms"], kwargs["n"], seed=kwargs["seed"])
    if engine == "minimization":
        return minimization_code(
            kwargs["factors"],
            kwargs["arms"],
            seed=kwargs["seed"],
            metric=kwargs.get("metric", "range"),
            p_bias=kwargs.get("p_bias", 0.75),
        )
    if engine == "balance-check":
        return balance_code(
            continuous=kwargs.get("continuous", []),
            categorical=kwargs.get("categorical", []),
            arm_col=kwargs.get("arm_col", "arm"),
            input_path=kwargs.get("input_path", "baseline.csv"),
        )
    raise ClinicalRandError(f"no R template for engine: {engine!r}")
