# clinical-trial-randomization-cli

**Zero-dependency Python library and CLI for auditable clinical trial randomization** — simple randomization, variable permuted blocks, stratified permuted blocks, and Pocock–Simon minimization, with SHA-256 manifests, chi-square balance checks, CONSORT methods text, a publication-grade vector SVG, and an independent R cross-check.

![Allocation balance under stratified permuted-block randomization](gallery/allocation_balance_demo.svg)

> **Scope.** All data in this repository are 100% synthetic teaching examples marked `synthetic_demo_only`. The package is a methodological aid for generating and auditing allocation schedules. It does not constitute medical diagnosis, drug prescribing, or management of real patient data. Formal regulatory trials must follow GCP and independent statistician double-verification.

---

## Why this tool

Randomization is the methodological backbone of the parallel-group RCT, yet allocation lists are often produced in opaque spreadsheets. This project makes the whole chain inspectable:

- the **sequence** is produced by an explicit integer-only SplitMix64 generator, not by an implementation-defined library call;
- the **table** is written as deterministic CSV with LF endings;
- the **audit manifest** records the exact SHA-256 digest, parameters, arm counts, block-level integrity, stratum-level balance, chi-square test and a CONSORT draft paragraph;
- `rct-rand verify` recomputes everything and fails loudly on a one-byte change;
- an **R base script** independently recomputes block ratios and the chi-square test.

No third-party runtime dependencies. Python ≥ 3.10.

## Methods

| Command | Method | What is guaranteed |
| --- | --- | --- |
| `simple` | Simple randomization | Independent allocation with probability `ratio / sum(ratio)`; any `k ≥ 2` arms |
| `block` | Permuted block randomization | Every complete block contains exactly `ratio[i] × size / sum(ratio)` in arm `i`; fixed or randomly varying block sizes |
| `stratified` | Stratified permuted block randomization | Independent sequence per Cartesian stratum; per-stratum balance table; multi-centre and multi-covariate designs |
| `minimize` | Pocock–Simon minimization (1975) | Sequential allocation minimizing weighted marginal imbalance over discrete prognostic factors; configurable biased-coin probability `p` (default 0.75), `range` or `variance` criterion |

Variable block sizes such as `--block-sizes 4,6,8` are selected at random without immediate repetition. They prevent investigators from predicting the next allocation, which is the reason CONSORT guidance recommends them over a single fixed block length.

## Install

```bash
python -m pip install clinical_trial_randomization_cli-1.0.0-py3-none-any.whl
rct-rand --version
```

From source:

```bash
python -m pip install -e .
python3 -m unittest discover -s tests -v
```

## CLI

```bash
# 1. Simple randomization, two arms, 1:1
rct-rand simple --n 120 --arms A,B --ratio 1:1 --seed 20260101 --out-dir out

# 2. Permuted blocks with varying lengths and a 2:1 ratio
rct-rand block --n 90 --arms A,B --ratio 2:1 --block-sizes 6,9 --seed 20260101 --out-dir out

# 3. Multi-centre stratified blocks (3 centres × 2 risk levels)
rct-rand stratified \
  --strata "center=C1,C2,C3;risk=low,high" \
  --n-per-stratum 30 --arms A,B --ratio 2:1 --block-sizes 6,9 \
  --seed 20260101 --out-dir out --certificate

# 4. Pocock–Simon minimization on a synthetic enrollment queue
rct-rand minimize data/synthetic_enrollment_demo.csv \
  --factors center,risk,age_group --arms A,B --p-bias 0.75 \
  --criterion range --weights center=2,risk=1,age_group=1 \
  --seed 20260101 --out-dir out --certificate

# 5. Verify a table against its manifest (non-zero exit on any mismatch)
rct-rand verify out/stratified_block_allocation.csv \
  --manifest out/stratified_block_manifest.json
```

Each generation command writes:

- `<prefix>_allocation.csv` — the full sequence with `subject_id`, enrollment order, stratum, block id, planned block size, position and arm;
- `<prefix>_manifest.json` — parameters, SHA-256, counts, proportions, block and stratum balance, chi-square result, CONSORT text;
- `<prefix>_audit.md` — optional Markdown certificate for the trial master file.

### Audit manifest

```json
{
  "schema": "rct-rand-audit/1.0",
  "algorithm": "stratified_block",
  "seed": 20260101,
  "allocation": {
    "file": "stratified_allocation_demo.csv",
    "sha256": "dfd9ad29e188d8986dd500ee2b4fa5e19aa8842f620de9f8b02d47a4ac06a8f9",
    "counts": {"A": 120, "B": 60}
  },
  "balance": {"test": "pearson_chi_square", "df": 5, "p_value": 1.0}
}
```

The committed example is [gallery/audit_manifest_demo.json](gallery/audit_manifest_demo.json) and its certificate is [gallery/audit_certificate_demo.md](gallery/audit_certificate_demo.md).

### Determinism boundary

- **PRNG:** SplitMix64 implemented in `src/rct_rand/rng.py` using only 64-bit integer arithmetic. Same seed → same stream on every OS, Python build and libm.
- **CSV:** UTF-8, LF line endings, fixed column order, no timestamps.
- **JSON:** sorted keys, 12-significant-digit float quantisation, non-finite values mapped to `null`.
- **Chi-square tail:** evaluated with `decimal` at 60 significant digits, so p-values do not depend on the platform's libm.
- **SVG:** every coordinate is a rounded decimal string; no random ids, no fonts fetched, no timestamps.

Rebuild the gallery and confirm it is byte-identical:

```bash
python scripts/build_gallery.py
git diff --exit-code -- gallery
```

## Python API

```python
from rct_rand import stratified_block, build_manifest, render_allocation_csv, verify_allocation

result = stratified_block(
    {"center": ["C1", "C2", "C3"], "risk": ["low", "high"]},
    n_per_stratum=30,
    arms=["A", "B"],
    ratio=[2, 1],
    block_sizes=[6, 9],
    seed=20260101,
)

csv_text = render_allocation_csv(result)
manifest = build_manifest(result, csv_text, "allocation.csv")
assert verify_allocation(csv_text, manifest)["ok"]

for item in result.assignments[:3]:
    print(item.subject_id, item.stratum, item.block_id, item.arm)
```

Minimization accepts any sequence of mappings:

```python
from rct_rand import minimize

rows = [{"center": "C1", "risk": "low", "age_group": "45-64"}, ...]
result = minimize(rows, factors=["center", "risk", "age_group"], p_bias=0.75, seed=7)
```

## R cross-check

`examples/r_balance_check.R` uses base R only (`stats`, `utils`). It reads the allocation CSV, checks identifiers, verifies that every complete block matches the declared ratio, and recomputes the Pearson chi-square test across strata:

```bash
Rscript examples/r_balance_check.R gallery/stratified_allocation_demo.csv 2:1
# {"rows":180,"strata":6,"chi_square":0,"df":5,"p_value":1,
#  "blocks_checked":24,"blocks_ok":24,"duplicate_ids":0,"duplicate_orders":0}
```

The unit test suite runs this script and compares its chi-square statistic and p-value with the Python manifest.

## Visual summary

The figure at the top is regenerated from code and committed byte-for-byte. The left panel plots cumulative allocation shares by enrollment order; vertical guides mark completed blocks and dashed lines mark the target ratio. The right panel shows arm counts in each of the six synthetic strata. The example uses 2:1 allocation with varying block sizes (6, 9), so every stratum finishes at exactly 20 vs 10.

## Multi-language entry points

Reviewed methodology pages on [jikeyan.cn](https://jikeyan.cn/en/):

| Language | Randomization primer |
| --- | --- |
| English | https://jikeyan.cn/en/glossary/randomization/ |
| 简体中文 | https://jikeyan.cn/glossary/randomization/ |
| 日本語 | https://jikeyan.cn/ja/glossary/randomization/ |
| Español | https://jikeyan.cn/es/glossary/randomization/ |
| Deutsch | https://jikeyan.cn/de/glossary/randomization/ |
| 한국어 | https://jikeyan.cn/ko/glossary/randomization/ |
| Français | https://jikeyan.cn/fr/glossary/randomization/ |
| Português | https://jikeyan.cn/pt/glossary/randomization/ |

Further reading (all links verified against the site sitemap):

- Stratified randomization — https://jikeyan.cn/en/glossary/stratified-randomization/
- Allocation ratio — https://jikeyan.cn/en/glossary/allocation-ratio/
- Blinding — https://jikeyan.cn/en/glossary/blinding/
- CONSORT 2010 — https://jikeyan.cn/en/glossary/consort-2010/
- CONSORT reporting — https://jikeyan.cn/en/stats/consort-rct-reporting/
- CONSORT checklist — https://jikeyan.cn/en/checklists/consort/
- Chi-square test — https://jikeyan.cn/en/stats/chi-square-test/
- SPIRIT protocol guidance — https://jikeyan.cn/stats/spirit-clinical-protocol/
- Sample size calculator — https://jikeyan.cn/en/tools/sample-size-calculator/

## 中文说明

`clinical-trial-randomization-cli` 是一个**零第三方运行依赖**的临床试验随机分组与分配隐藏清单生成库，覆盖四类最常用的并行组随机化方法：

1. **简单随机化**：支持双臂与多臂（k ≥ 2），任意整数分配比（`1:1`、`2:1`、`2:1:1`）。
2. **区组随机化**：固定或可变区组长度（`--block-sizes 4,6,8`），每个完整区组严格满足设定比例。
3. **分层区组随机化**：多中心、多协变量笛卡尔分层，每层独立序列并输出分层平衡表。
4. **Pocock–Simon 动态最小化**：按预后因子加权最小化边际不平衡，偏币概率默认 0.75，支持 `range` / `variance` 准则。

每次运行同时产出：

- 确定性分配表 CSV（SHA-256 摘要固定）；
- 审计清单 JSON（参数、种子、例数与比例、区组完整性、分层平衡、χ² 独立性检验、CONSORT 方法学草稿）；
- 可选 Markdown 审计证书；
- 出版级矢量 SVG 分组平衡图。

`rct-rand verify` 会重算 SHA-256 与全部平衡指标，篡改 1 个字节即非零退出。`examples/r_balance_check.R` 用 R base 独立复核区组比例与 χ² 检验。

**方法学边界**：本仓库全部数据为 `synthetic_demo_only` 合成教学示例，仅用于临床试验方法学与随机表生成教学参考，不构成医疗诊断、药物处方或真实患者数据管理；正式监管试验请遵循 GCP 与独立统计师双人核验。

## Ecosystem

Related open tools in the same reproducible-biostatistics series:

- [clinical-table1-baseline-cli](https://github.com/871922384/clinical-table1-baseline-cli) — publication-grade Table 1 with R-verified statistics
- [clinical-regression-models-cli](https://github.com/871922384/clinical-regression-models-cli) — regression model reporting helpers
- [clinical-biostatistics-and-reporting-checklists](https://github.com/871922384/clinical-biostatistics-and-reporting-checklists) — CONSORT/STROBE reporting checklists
- [clinical-research-figure-templates](https://github.com/871922384/clinical-research-figure-templates) — journal-ready figure templates

## Methods references

- Pocock SJ, Simon R. Sequential treatment assignment with balancing for prognostic factors in the controlled clinical trial. *Biometrics*. 1975;31(1):103–115.
- Schulz KF, Altman DG, Moher D; CONSORT Group. CONSORT 2010 statement: updated guidelines for reporting parallel group randomised trials. *BMJ*. 2010;340:c332.
- Chan AW, Tetzlaff JM, Gøtzsche PC, et al. SPIRIT 2013 explanation and elaboration. *BMJ*. 2013;346:e7586.

## License

MIT. See [LICENSE](LICENSE). Citation metadata is in [CITATION.cff](CITATION.cff).
