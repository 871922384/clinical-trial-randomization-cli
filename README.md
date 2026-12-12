# clinical-trial-randomization-cli

**Zero-dependency Python library and CLI for auditable clinical trial randomization schedules, allocation concealment receipts, and covariate balance checks.**

`clinical-rand` generates reproducible allocation sequences with a SHA-256
counter-mode DRBG, writes tamper-evident audit receipts, checks baseline
balance with Austin (2009) standardized mean differences, and drafts the
CONSORT 2010 randomization methods paragraph. Python 3.10+ standard library
only.

> **Scope and data.** Every dataset and example in this repository is synthetic
> and marked `synthetic_demo_only`; participant identifiers use the `SYN-`
> prefix. The tool is a statistical and trial-methodology aid. It does not
> provide diagnosis, treatment selection, or patient-management advice. A real
> regulatory trial still requires GCP procedures, an independent statistician,
> and a validated system.

---

## Why this tool

Allocation lists are often produced in opaque spreadsheets that cannot be
audited later. This project keeps the whole chain inspectable:

- an explicit **SHA-256 counter-mode DRBG** (not an implementation-defined
  library call) produces the sequence;
- the **CSV is byte-stable**, with LF endings and no wall-clock metadata;
- the **receipt** commits to the seed (one-way), the schedule digest, arm
  counts, block structure, and strata;
- `verify-receipt` detects a one-byte edit and can recompute the entire
  artifact from the seed;
- **R 4.6.1** independently reproduces the SMDs, chi-square tests, and
  minimization scores to `1.78e-15` (`docs/r-crosscheck.md`).

## Install

```bash
python -m pip install .
clinical-rand --version
```

Or build a wheel:

```bash
python -m build --wheel
python -m pip install dist/clinical_trial_randomization_cli-1.0.0-py3-none-any.whl
```

## Quick start

### 1. Stratified permuted-block schedule

```bash
clinical-rand permuted-block \
  --arms Control:1,Treatment:2 \
  --n 40 \
  --block-sizes 6 \
  --strata "site=S1,S2;sex=F,M" \
  --seed 20261212 \
  --out schedule.csv \
  --envelopes envelopes.md
```

`--n` is the number of allocations **per stratum** when `--strata` is present.
A receipt is written to `schedule.receipt.json` unless `--no-receipt` is given.
Block sizes must be multiples of the weight sum; variable sizes such as
`--block-sizes 4,6,8` are chosen without immediate repetition and must exactly
fill each stratum.

### 2. Simple randomization with a goodness-of-fit check

```bash
clinical-rand simple --arms A:1,B:2 --n 120 --seed 20261212 --out simple.csv
```

The JSON output reports observed and expected arm counts plus the Pearson
chi-square statistic, degrees of freedom, p-value, and an exact two-sided
binomial p-value for two-arm designs.

### 3. Pocock-Simon minimization

```bash
clinical-rand minimization \
  --input examples/synthetic_enrollment.csv \
  --factors age_grp,stage,site \
  --arms A:1,B:1 \
  --metric range \
  --p-bias 0.75 \
  --seed 20261212 \
  --out allocation_log.csv
```

The log records the chosen arm, the best and chosen imbalance scores, tie
count, and whether the biased coin or the deterministic minimum was used. The
receipt also commits to the input file digest.

### 4. Covariate balance and Love plot

```bash
clinical-rand balance-check \
  --input examples/synthetic_baseline.csv \
  --arm-col arm \
  --continuous age,bmi,sbp \
  --categorical sex,age_grp,stage,smoker \
  --threshold 0.10 \
  --svg balance_love.svg
```

### 5. Verify a receipt

```bash
clinical-rand verify-receipt \
  --schedule schedule.csv \
  --receipt schedule.receipt.json \
  --seed 20261212
```

Exit code `0` means every check passed; `1` means the schedule or receipt was
altered; `2` means an input or usage error.

### 6. CONSORT methods scaffold

```bash
clinical-rand consort-summary --receipt schedule.receipt.json --format md
```

## Commands

| Command | Purpose |
| --- | --- |
| `permuted-block` (`block`) | Fixed or varying permuted blocks, arbitrary ratios, arbitrary strata |
| `simple` | Complete randomization plus chi-square and exact binomial balance checks |
| `minimization` (`minimize`) | Pocock-Simon minimization with `range` or `variance` imbalance |
| `balance-check` | Austin (2009) SMDs, categorical chi-square tests, SVG Love plot |
| `verify-receipt` | SHA-256 and structural verification, optional exact recomputation |
| `consort-summary` | CONSORT 2010 items 8a, 8b, 9, 10 methods scaffold |
| `engines` | List engines and parameters (`--json` supported) |
| `r-code` | Print `blockrand`, `randomizeR`, `cobalt`, `tableone`, or base-R equivalents |

Every generation command accepts `--seed`, `--out`, `--json`, and `--r-code`.
`--help` documents the full option set.

## Methods

### Permuted blocks

Within each stratum, every complete block contains exactly `weight_i × size / Σweight`
allocations to arm `i`. Variable block sizes are sampled from the supplied list
with a feasibility check, never repeating the previous size when an alternative
still allows the stratum to be filled. The DRBG stream is personalized by the
engine, ratio, block sizes, and stratum key, so changing any design component
changes the sequence.

### Simple randomization

Each participant is assigned independently with probability
`weight_i / Σweight`. Balance is tested with

- Pearson `χ² = Σ (O_i − E_i)² / E_i`, `df = k − 1`;
- for two arms, the exact two-sided binomial p-value using R's `binom.test`
  inclusion rule.

### Minimization (Pocock & Simon, 1975)

For each participant, every candidate arm is scored by adding one to the
participant's level in each prognostic factor and summing the imbalance:

- `range`: `max(counts) − min(counts)`;
- `variance`: population variance `Σ(counts − mean)²`.

Integer numerators are used for exact tie detection. With probability
`p_bias` (default `0.75`) the best arm is chosen; otherwise a uniformly random
alternative is chosen. When several arms tie for best, one is selected
uniformly. `--p-bias 1.0` gives deterministic minimization.

### Standardized mean differences

Continuous (Austin 2009):

```text
SMD = (mean_arm − mean_comparator) / sqrt((var_arm + var_comparator) / 2)
```

Binary indicator (Austin 2009):

```text
SMD = (p_arm − p_comparator) / sqrt((p_arm(1−p_arm) + p_comparator(1−p_comparator)) / 2)
```

With two arms, each arm is compared with the other. With more than two arms,
the default is each arm versus all other arms; `--reference` compares every arm
with a named reference instead. Categorical covariates also receive a Pearson
chi-square test of independence and Cramér's V.

## Determinism and audit receipts

- JSON floats are quantized to 12 significant digits, and non-finite values
  become `null`, so artifacts are byte-identical across macOS and glibc.
- CSV uses LF line endings; minimization scores are written with at most 12
  significant digits.
- Receipts contain no timestamp, hostname, or absolute path, so two runs with
  the same inputs produce identical bytes.
- The seed is **not** stored. `seed_commitment_sha256` is a one-way digest.
  Keep the seed in a separate escrow if future recomputation is required.

Receipt checks include `sha256_matches`, `byte_size_matches`,
`columns_match`, `row_count_matches`, `arm_counts_match`,
`sequence_contiguous`, `block_ratio_valid`, `envelopes_unique`, and, when
`--seed` is supplied, `seed_recomputation`. A forged receipt that updates the
hash of a tampered CSV still fails the structural block or arm-count checks.

## R 4.6.1 cross-check

`examples/r_cross_check.R` reproduces the reference values with base R only.
The full 47-comparison table is in [`docs/r-crosscheck.md`](docs/r-crosscheck.md).

| Family | Max abs delta |
| --- | ---: |
| Continuous SMD | 1.721e-15 |
| Binary SMD | 0.000e+00 |
| Chi-square GOF p-value | 1.110e-16 |
| Chi-square independence p-value | 6.939e-18 |
| Minimization range | 0.000e+00 |
| Minimization variance | 1.776e-15 |
| **Overall** | **1.776e-15** |

```bash
Rscript examples/r_cross_check.R /tmp/r_crosscheck.json
python -m unittest discover -s tests -v -k RCrossCheck
```

The `blockrand` / `randomizeR` code printed by `--r-code` reproduces the
**design**, not the exact clinical-rand sequence, because R packages use R's
own RNG. Use the seed commitment and receipt for byte-level provenance.

## Python API

```python
from clinical_rand_cli import (
    balance_check,
    build_receipt,
    csv_text,
    generate_permuted_block,
    run_minimization,
    verify_receipt,
)

result = generate_permuted_block(
    [("Control", 1), ("Treatment", 1)],
    n=20,
    block_sizes=[4],
    strata=[("site", ["S1", "S2"])],
    seed="20261212",
)
text = csv_text(result.columns, result.rows)
receipt = build_receipt(
    result, seed="20261212", artifact_filename="schedule.csv", artifact_text=text
)
```

## Example data

| File | Rows | Use |
| --- | ---: | --- |
| `examples/synthetic_baseline.csv` | 180 | Three-arm baseline cohort for SMDs and the Love plot |
| `examples/synthetic_enrollment.csv` | 120 | Sequential enrollment with `age_grp`, `stage`, `site` |
| `examples/r_cross_check.R` | - | Independent base-R reference |

Regenerate with `python scripts/generate_synthetic_data.py`; the output is
byte-identical.

## Development

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
bash scripts/build_gallery.sh
python -m build --wheel
```

CI runs the suite on Python 3.10, 3.11, and 3.12, checks that the committed
gallery is deterministic, builds a wheel, installs it into a fresh virtual
environment, and runs the CLI smoke test. A separate job runs the R 4.6.1
cross-check.

## Compliance

- 100% synthetic demonstration data with `SYN-` identifiers.
- No protected health information, patient records, or hospital data.
- No journal ranking metrics or subscription-access workarounds.
- No diagnosis, treatment selection, or patient-management advice.
- No third-party runtime dependencies; `pyproject.toml` declares
  `dependencies = []`.

## Links

- Tools catalogue: [https://jikeyan.cn/en/tools/](https://jikeyan.cn/en/tools/)
- Research mesh: [https://global.jikeyan.cn/en/mesh/](https://global.jikeyan.cn/en/mesh/)
- Downloads: [https://jikeyan.cn/download/](https://jikeyan.cn/download/)
- Related projects:
  - [jikeyan-research-mcp](https://github.com/871922384/jikeyan-research-mcp)
  - [clinical-study-protocol-generator-cli](https://github.com/871922384/clinical-study-protocol-generator-cli)
  - [clinical-research-latex-templates](https://github.com/871922384/clinical-research-latex-templates)

## License

MIT. See [LICENSE](LICENSE).
