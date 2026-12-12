#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."

rm -rf gallery
mkdir -p gallery

python -m clinical_rand_cli permuted-block \
  --arms Control:1,Treatment:1 \
  --n 40 \
  --block-sizes 4,6 \
  --strata "site=S1,S2;sex=F,M" \
  --seed 20261212 \
  --out gallery/schedule.csv \
  --envelopes gallery/envelopes.md

python -m clinical_rand_cli simple \
  --arms Control:1,Treatment:1 \
  --n 80 \
  --seed 20261212 \
  --out gallery/simple.csv

python -m clinical_rand_cli minimization \
  --input examples/synthetic_enrollment.csv \
  --factors age_grp,stage,site \
  --arms A:1,B:1 \
  --seed 20261212 \
  --out gallery/allocation_log.csv

python -m clinical_rand_cli balance-check \
  --input examples/synthetic_baseline.csv \
  --arm-col arm \
  --continuous age,bmi,sbp \
  --categorical sex,age_grp,stage,smoker \
  --svg gallery/love_plot.svg \
  --json > gallery/balance.json

python -m clinical_rand_cli consort-summary \
  --receipt gallery/schedule.receipt.json \
  --out gallery/consort.md
