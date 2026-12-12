# Randomization Audit Certificate

> Synthetic methodological demonstration (`synthetic_demo_only`). No patient data are present.

- Method: **Stratified permuted block randomization**
- Seed: `20260101`
- Arms: A, B
- Allocation ratio: 2 : 1
- Participants: **180**
- Allocation file: `stratified_allocation_demo.csv`
- SHA-256: `dfd9ad29e188d8986dd500ee2b4fa5e19aa8842f620de9f8b02d47a4ac06a8f9`

Block sizes: 6, 9

Strata: center = C1, C2, C3; risk = low, high

## Allocation summary

| Arm | n | Observed share | Target share |
| --- | ---: | ---: | ---: |
| A | 120 | 0.666667 | 0.666667 |
| B | 60 | 0.333333 | 0.333333 |

## Stratum balance

| Stratum | A | B | Total | Ratio met |
| --- | ---: | ---: | ---: | :---: |
| center=C1; risk=low | 20 | 10 | 30 | yes |
| center=C1; risk=high | 20 | 10 | 30 | yes |
| center=C2; risk=low | 20 | 10 | 30 | yes |
| center=C2; risk=high | 20 | 10 | 30 | yes |
| center=C3; risk=low | 20 | 10 | 30 | yes |
| center=C3; risk=high | 20 | 10 | 30 | yes |

## Independence test

Pearson chi-square = 0.0000, df = 5, p = 1.000000.

## Block integrity

24 of 24 blocks completed; 24 complete blocks matched the planned ratio exactly.

## CONSORT methods draft

> Participants were randomly assigned to A and B in a 2:1 ratio using computer-generated permuted block randomization with randomly varying block sizes (6, 9), stratified by center (C1, C2, C3) and risk (low, high). A separate allocation sequence was generated independently within each of the 6 strata. The allocation sequence was generated with the deterministic SplitMix64 pseudorandom generator using seed 20260101 and archived together with its SHA-256 digest (dfd9ad29e188d8986dd500ee2b4fa5e19aa8842f620de9f8b02d47a4ac06a8f9). The digest and the complete allocation table allow independent verification of the sequence after database lock. Allocation concealment should be maintained with sequentially numbered, opaque, sealed envelopes or a central web/IVR randomization service; the sequence must not be accessible to participants, recruiters or outcome assessors. Reporting follows the CONSORT 2010 statement.

## Reproduction and verification

```bash
rct-rand verify stratified_allocation_demo.csv --manifest audit_manifest_demo.json
```

Re-running the generator with the same seed, arms, ratio and algorithm parameters must reproduce the allocation CSV byte for byte, and therefore the same SHA-256 digest.
