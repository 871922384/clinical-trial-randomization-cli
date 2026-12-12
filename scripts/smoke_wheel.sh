#!/usr/bin/env bash
# Install the built wheel into a fresh virtual environment and exercise every
# public command. Run from the repository root after `python -m build --wheel`.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO"

WHEEL="$(ls dist/*.whl | head -n 1)"
VENV=/tmp/clinical-rand-wheel-venv
rm -rf "$VENV"
python -m venv "$VENV"
"$VENV/bin/python" -m pip install --upgrade pip >/dev/null
"$VENV/bin/python" -m pip install "$WHEEL" >/dev/null

BIN="$VENV/bin/clinical-rand"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

"$BIN" --version | grep -Fq "clinical-rand 1.0.0"

cd "$TMP"
"$BIN" permuted-block \
  --arms Control:1,Treatment:1 \
  --n 16 \
  --block-sizes 4 \
  --strata "site=S1,S2" \
  --seed 20261212 \
  --out schedule.csv > schedule.txt
grep -Fq "engine: permuted-block" schedule.txt

"$BIN" verify-receipt \
  --schedule schedule.csv \
  --receipt schedule.receipt.json \
  --seed 20261212 > verify.txt
grep -Fq "VERIFIED" verify.txt

"$BIN" simple --arms A:1,B:1 --n 20 --seed 20261212 --json > simple.json
"$VENV/bin/python" -c 'import json; data = json.load(open("simple.json")); assert data["engine"] == "simple"; assert data["summary"]["allocation_test"]["df"] == 1'

"$BIN" minimization \
  --input "$REPO/examples/synthetic_enrollment.csv" \
  --factors age_grp,stage,site \
  --arms A:1,B:1 \
  --seed 20261212 \
  --out log.csv > log.txt
grep -Fq "engine: minimization" log.txt

"$BIN" balance-check \
  --input "$REPO/examples/synthetic_baseline.csv" \
  --arm-col arm \
  --continuous age,bmi,sbp \
  --categorical sex,stage \
  --svg love.svg \
  --json > balance.json
"$VENV/bin/python" -c 'import json; data = json.load(open("balance.json")); assert data["n"] == 180; assert data["summary"]["max_abs_smd"] > 0.2'
test -s love.svg

"$BIN" consort-summary --receipt schedule.receipt.json --format json > consort.json
"$VENV/bin/python" -c 'import json; data = json.load(open("consort.json")); assert data["schema"] == "clinical-rand-consort/1"'

"$BIN" engines --json > engines.json
"$VENV/bin/python" -c 'import json; data = json.load(open("engines.json")); assert len(data["engines"]) == 6'

echo "wheel smoke test passed"
