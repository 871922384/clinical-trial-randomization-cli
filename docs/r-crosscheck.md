# R 4.6.1 numerical cross-check

The statistics in `clinical_rand_cli.stats` and `clinical_rand_cli.minimization`
are verified against an independent base-R script, not against values typed
from memory. The reference script is `examples/r_cross_check.R`; it uses only
base R and writes JSON with 17 significant digits.

## Environment

| Component | Version |
| --- | --- |
| R | 4.6.1 (2026-06-24) |
| Python | 3.12.13 |
| Reference script | `examples/r_cross_check.R` |
| Dataset | `examples/synthetic_baseline.csv` (180 synthetic records, `SYN-` IDs) |

## Reproduction

```bash
Rscript examples/r_cross_check.R /tmp/r_crosscheck.json
python -m unittest discover -s tests -v -k RCrossCheck
```

`tests/test_r_crosscheck.py` compares the live R output when `Rscript` is on
`PATH`; otherwise it falls back to the frozen values recorded below. CI runs a
dedicated R job against R 4.6.1.

## Definitions

- Continuous SMD: `(mean_a - mean_b) / sqrt((var_a + var_b) / 2)` with sample
  variances (`n - 1`), Austin (2009).
- Binary SMD: `(p_a - p_b) / sqrt((p_a(1-p_a) + p_b(1-p_b)) / 2)`, Austin (2009).
- Chi-square: Pearson statistic with `pchisq(statistic, df, lower.tail = FALSE)`.
  The categorical independence tests use `chisq.test(..., correct = FALSE)`.
- Minimization: range = `max(counts) - min(counts)`; variance = population
  variance `sum((counts - mean(counts))^2)`.

## Maximum absolute deltas by family

| Family | Comparisons | Max abs delta |
| --- | ---: | ---: |
| Continuous SMD | 9 | 1.721e-15 |
| Binary SMD | 12 | 0.000e+00 |
| Chi-square GOF statistic | 2 | 0.000e+00 |
| Chi-square GOF p-value | 2 | 1.110e-16 |
| Chi-square independence statistic | 3 | 0.000e+00 |
| Chi-square independence p-value | 3 | 6.939e-18 |
| Minimization range | 8 | 0.000e+00 |
| Minimization variance | 8 | 1.776e-15 |
| **Overall** | **47** | **1.776e-15** |

All families are far below the `1e-10` acceptance threshold. The residual
differences are double-precision summation order, not formula differences.

## Detailed values

### Continuous SMD (arm vs. all other arms)

| Quantity | R 4.6.1 | clinical-rand | abs delta |
| --- | ---: | ---: | ---: |
| A vs rest, age | -0.458578474214362 | -0.458578474214360 | 1.05e-15 |
| A vs rest, bmi | 0.711439121571593 | 0.711439121571593 | 0.00e+00 |
| A vs rest, sbp | 0.188984375999667 | 0.188984375999667 | 5.55e-17 |
| B vs rest, age | -0.264841915903086 | -0.264841915903087 | 9.99e-16 |
| B vs rest, bmi | 0.217934050563526 | 0.217934050563528 | 1.22e-15 |
| B vs rest, sbp | -0.113530384848290 | -0.113530384848291 | 1.72e-15 |
| C vs rest, age | 0.753562422861246 | 0.753562422861246 | 1.11e-16 |
| C vs rest, bmi | -0.996166786854341 | -0.996166786854341 | 1.11e-16 |
| C vs rest, sbp | -0.074274879299389 | -0.074274879299389 | 0.00e+00 |

### Binary SMD (indicator vs. all other arms)

| Quantity | R 4.6.1 | clinical-rand | abs delta |
| --- | ---: | ---: | ---: |
| A vs rest, sex=M | 0.394708036160215 | 0.394708036160215 | 0.00e+00 |
| A vs rest, smoker=Y | 0.340777100548239 | 0.340777100548239 | 0.00e+00 |
| A vs rest, stage=II | 0.443942054895632 | 0.443942054895632 | 0.00e+00 |
| A vs rest, stage=III | 0.278855693266580 | 0.278855693266580 | 0.00e+00 |
| B vs rest, sex=M | -0.320815070308635 | -0.320815070308635 | 0.00e+00 |
| B vs rest, smoker=Y | 0.000000000000000 | 0.000000000000000 | 0.00e+00 |
| B vs rest, stage=II | -0.431708752166875 | -0.431708752166875 | 0.00e+00 |
| B vs rest, stage=III | 0.167777934406390 | 0.167777934406390 | 0.00e+00 |
| C vs rest, sex=M | -0.066852627046488 | -0.066852627046488 | 0.00e+00 |
| C vs rest, smoker=Y | -0.365148371670111 | -0.365148371670111 | 0.00e+00 |
| C vs rest, stage=II | -0.016737720325424 | -0.016737720325424 | 0.00e+00 |
| C vs rest, stage=III | -0.486664263392288 | -0.486664263392288 | 0.00e+00 |

### Chi-square tests

| Quantity | R 4.6.1 | clinical-rand | abs delta |
| --- | ---: | ---: | ---: |
| GOF equal (52,61,67) statistic | 1.9 | 1.9 | 0.00e+00 |
| GOF equal (52,61,67) p-value | 0.386741023454501 | 0.386741023454501 | 0.00e+00 |
| GOF weighted (20,45,55) statistic | 1.04166666666667 | 1.04166666666667 | 0.00e+00 |
| GOF weighted (20,45,55) p-value | 0.594025320553635 | 0.594025320553635 | 1.11e-16 |
| Independence sex x arm, statistic | 6.75195627872314 | 6.75195627872314 | 0.00e+00 |
| Independence sex x arm, p-value | 0.0341846645871362 | 0.0341846645871362 | 6.94e-18 |
| Independence stage x arm, statistic | 28.4976829268293 | 28.4976829268293 | 0.00e+00 |
| Independence stage x arm, p-value | 9.88652407292839e-06 | 9.88652407292838e-06 | 6.78e-21 |
| Independence smoker x arm, statistic | 6.4 | 6.4 | 0.00e+00 |
| Independence smoker x arm, p-value | 0.0407622039783662 | 0.0407622039783662 | 6.94e-18 |

### Minimization imbalance

| Quantity | R 4.6.1 | clinical-rand | abs delta |
| --- | ---: | ---: | ---: |
| factor 1 counts A=5,B=2,C=3, range | 3 | 3 | 0.00e+00 |
| factor 1 counts A=5,B=2,C=3, add to A, range | 4 | 4 | 0.00e+00 |
| factor 1 counts A=5,B=2,C=3, add to B, range | 2 | 2 | 0.00e+00 |
| factor 1 counts A=5,B=2,C=3, add to C, range | 3 | 3 | 0.00e+00 |
| factor 1 counts A=5,B=2,C=3, variance | 4.66666666666667 | 4.66666666666667 | 0.00e+00 |
| factor 1 counts A=5,B=2,C=3, add to A, variance | 8.66666666666667 | 8.66666666666667 | 1.78e-15 |
| factor 1 counts A=5,B=2,C=3, add to B, variance | 2.66666666666667 | 2.66666666666667 | 0.00e+00 |
| factor 1 counts A=5,B=2,C=3, add to C, variance | 4.66666666666667 | 4.66666666666667 | 0.00e+00 |
| factor 2 counts A=1,B=4,C=4, range | 3 | 3 | 0.00e+00 |
| factor 2 counts A=1,B=4,C=4, add to A, range | 2 | 2 | 0.00e+00 |
| factor 2 counts A=1,B=4,C=4, add to B, range | 4 | 4 | 0.00e+00 |
| factor 2 counts A=1,B=4,C=4, add to C, range | 4 | 4 | 0.00e+00 |
| factor 2 counts A=1,B=4,C=4, variance | 6 | 6 | 0.00e+00 |
| factor 2 counts A=1,B=4,C=4, add to A, variance | 2.66666666666667 | 2.66666666666667 | 0.00e+00 |
| factor 2 counts A=1,B=4,C=4, add to B, variance | 8.66666666666667 | 8.66666666666667 | 1.78e-15 |
| factor 2 counts A=1,B=4,C=4, add to C, variance | 8.66666666666667 | 8.66666666666667 | 1.78e-15 |

## Why the deltas are not always exactly zero

R and Python both use IEEE-754 doubles, but `mean()`, `var()` and compensated
summation order differ. The binary SMDs, chi-square statistics and minimization
range scores are exact rational operations over small integers, so they agree
bit-for-bit. Continuous SMDs and variance-based scores accumulate a few ulps.
