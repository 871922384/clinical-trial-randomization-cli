"""Exact-enough, dependency-free statistical primitives.

The chi-square tail uses the regularized incomplete gamma function evaluated
with the classic series/continued-fraction split in double precision.  Against
R 4.6.1 ``pchisq(..., lower.tail = FALSE)`` the observed difference is at the
1e-15 level for the values exercised by this project.
"""

from __future__ import annotations

import math
from typing import Sequence

from .errors import ClinicalRandError

_EPS = 1e-15
_FPMIN = 1e-300
_ITMAX = 100000


def _gammaincc(a: float, x: float) -> float:
    """Regularized upper incomplete gamma Q(a, x)."""
    if a <= 0.0:
        raise ClinicalRandError("gamma shape must be positive")
    if x < 0.0:
        raise ClinicalRandError("gamma argument must be non-negative")
    if x == 0.0:
        return 1.0
    log_prefix = a * math.log(x) - x - math.lgamma(a)
    if x < a + 1.0:
        ap = a
        term = 1.0 / a
        total = term
        for _ in range(_ITMAX):
            ap += 1.0
            term *= x / ap
            total += term
            if abs(term) < abs(total) * _EPS:
                break
        lower = total * math.exp(log_prefix)
        return min(1.0, max(0.0, 1.0 - lower))
    b = x + 1.0 - a
    c = 1.0 / _FPMIN
    d = 1.0 / b
    h = d
    for index in range(1, _ITMAX + 1):
        an = -index * (index - a)
        b += 2.0
        d = an * d + b
        if abs(d) < _FPMIN:
            d = _FPMIN
        c = b + an / c
        if abs(c) < _FPMIN:
            c = _FPMIN
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < _EPS:
            break
    upper = math.exp(log_prefix) * h
    return min(1.0, max(0.0, upper))


def chi2_sf(statistic: float, df: int) -> float:
    """Upper tail probability of a chi-square distribution."""
    if df < 1:
        raise ClinicalRandError("chi-square degrees of freedom must be at least 1")
    if statistic < 0:
        raise ClinicalRandError("chi-square statistic must be non-negative")
    if statistic == 0:
        return 1.0
    if math.isinf(statistic):
        return 0.0
    return _gammaincc(df / 2.0, statistic / 2.0)


def chi2_cdf(statistic: float, df: int) -> float:
    return 1.0 - chi2_sf(statistic, df)


def chi2_gof(observed: Sequence[int], probabilities: Sequence[float]) -> dict:
    """Pearson goodness-of-fit test against fixed cell probabilities."""
    if len(observed) != len(probabilities):
        raise ClinicalRandError("observed and probability vectors must have equal length")
    if len(observed) < 2:
        raise ClinicalRandError("goodness-of-fit requires at least two cells")
    if any(value < 0 for value in observed):
        raise ClinicalRandError("observed counts must be non-negative")
    total = sum(observed)
    if total <= 0:
        raise ClinicalRandError("observed counts sum to zero")
    if any(probability <= 0 for probability in probabilities):
        raise ClinicalRandError("expected probabilities must be positive")
    if abs(sum(probabilities) - 1.0) > 1e-9:
        raise ClinicalRandError("probabilities must sum to 1")
    expected = [total * probability for probability in probabilities]
    statistic = math.fsum(
        (count - exp) ** 2 / exp for count, exp in zip(observed, expected)
    )
    df = len(observed) - 1
    return {
        "statistic": statistic,
        "df": df,
        "p_value": chi2_sf(statistic, df),
        "expected": expected,
        "min_expected": min(expected),
        "n": total,
    }


def chi2_independence(table: Sequence[Sequence[int]]) -> dict | None:
    """Pearson chi-square test of independence for an r x c count table.

    All-zero rows and columns are removed first, as R does with unused factor
    levels.  Returns ``None`` when fewer than two rows or columns remain.
    """
    rows = [list(map(int, row)) for row in table]
    if not rows or any(len(row) != len(rows[0]) for row in rows):
        raise ClinicalRandError("contingency table must be rectangular")
    if any(value < 0 for row in rows for value in row):
        raise ClinicalRandError("contingency counts must be non-negative")
    rows = [row for row in rows if sum(row) > 0]
    if not rows:
        return None
    column_count = len(rows[0])
    keep = [index for index in range(column_count) if sum(row[index] for row in rows) > 0]
    rows = [[row[index] for index in keep] for row in rows]
    if len(rows) < 2 or len(rows[0]) < 2:
        return None
    row_totals = [sum(row) for row in rows]
    column_totals = [sum(row[index] for row in rows) for index in range(len(rows[0]))]
    total = sum(row_totals)
    statistic = 0.0
    minimum_expected = math.inf
    for row_index, row in enumerate(rows):
        for column_index, count in enumerate(row):
            expected = row_totals[row_index] * column_totals[column_index] / total
            minimum_expected = min(minimum_expected, expected)
            statistic += (count - expected) ** 2 / expected
    df = (len(rows) - 1) * (len(rows[0]) - 1)
    smallest_dimension = min(len(rows), len(rows[0]))
    cramers_v = math.sqrt(statistic / (total * (smallest_dimension - 1)))
    return {
        "statistic": statistic,
        "df": df,
        "p_value": chi2_sf(statistic, df),
        "n": total,
        "min_expected": minimum_expected,
        "cramers_v": cramers_v,
        "rows": len(rows),
        "columns": len(rows[0]),
    }


def binomial_exact_two_sided(successes: int, trials: int, probability: float) -> float:
    """Exact two-sided binomial p-value using R's ``binom.test`` rule.

    R sums every outcome whose point probability is no larger than the observed
    probability multiplied by ``1 + 1e-7``.
    """
    if trials <= 0:
        raise ClinicalRandError("trials must be positive")
    if successes < 0 or successes > trials:
        raise ClinicalRandError("successes must lie between 0 and trials")
    if not 0.0 < probability < 1.0:
        raise ClinicalRandError("probability must lie strictly between 0 and 1")
    log_p = math.log(probability)
    log_q = math.log1p(-probability)

    def log_pmf(count: int) -> float:
        log_choose = (
            math.lgamma(trials + 1)
            - math.lgamma(count + 1)
            - math.lgamma(trials - count + 1)
        )
        return log_choose + count * log_p + (trials - count) * log_q

    log_terms = [log_pmf(count) for count in range(trials + 1)]
    threshold = log_terms[successes] + math.log1p(1e-7)
    total = math.fsum(
        math.exp(value) for value in log_terms if value <= threshold
    )
    return min(1.0, total)


def mean(values: Sequence[float]) -> float:
    if not values:
        raise ClinicalRandError("mean of an empty sample")
    return math.fsum(values) / len(values)


def sample_variance(values: Sequence[float]) -> float:
    if len(values) < 2:
        raise ClinicalRandError("sample variance requires at least two values")
    center = mean(values)
    return math.fsum((value - center) ** 2 for value in values) / (len(values) - 1)


def smd_continuous(mean_a: float, var_a: float, mean_b: float, var_b: float) -> float:
    """Austin (2009) standardized mean difference for continuous covariates."""
    denominator = math.sqrt((var_a + var_b) / 2.0)
    difference = mean_a - mean_b
    if denominator == 0.0:
        return 0.0 if difference == 0.0 else math.copysign(math.inf, difference)
    return difference / denominator


def smd_binary(proportion_a: float, proportion_b: float) -> float:
    """Austin (2009) risk-difference SMD for a binary covariate."""
    variance_a = proportion_a * (1.0 - proportion_a)
    variance_b = proportion_b * (1.0 - proportion_b)
    denominator = math.sqrt((variance_a + variance_b) / 2.0)
    difference = proportion_a - proportion_b
    if denominator == 0.0:
        return 0.0 if difference == 0.0 else math.copysign(math.inf, difference)
    return difference / denominator
