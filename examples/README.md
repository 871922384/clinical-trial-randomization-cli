# Synthetic example data

Every record in this directory is **synthetic** (`synthetic_demo_only`). All
participant identifiers start with `SYN-`, and no real patient data, protected
health information, or hospital records are present.

| File | Rows | Purpose |
| --- | ---: | --- |
| `synthetic_baseline.csv` | 180 | Three-arm baseline cohort for `balance-check` and the R cross-check |
| `synthetic_enrollment.csv` | 120 | Sequentially enrolled participants with prognostic factors for `minimization` |
| `r_cross_check.R` | - | Base-R 4.6.1 reference calculations |

Regenerate the CSVs deterministically:

```bash
python scripts/generate_synthetic_data.py
```

The generator uses the same SHA-256 counter-mode DRBG as the CLI, so repeated
runs produce byte-identical files.
