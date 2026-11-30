# Adaptive HSA v1

## Research objective

Investigate whether feedback-driven weighting of HSA and
AssayFormer improves biological hit discovery beyond HSA.

## Experimental design

- 15 previously examined AssayBench paper-test screens
- Identical GPT-OSS warm starts for rounds 1-3
- Numerical acquisition for rounds 4-10
- Four matched methods
- 14,650 actual gene selections per method
- No new LLM calls

## Results

| Method | Hits | Mean recall |
|---|---:|---:|
| AssayFormer | 1374 | 25.04% |
| HSA | 1509 | 25.67% |
| Fixed Blend | 1541 | 26.04% |
| Adaptive HSA | 1552 | 26.41% |

Adaptive HSA improved total hits over HSA by 43
(+2.85%), and mean recall by 0.7414 percentage points.

Adaptive HSA outperformed HSA on 10 of 15 screens.

Adaptive HSA found 11 more hits than the fixed blend,
with 7 wins, 3 ties, and 5 losses.

## Limitations

These are exploratory results on previously examined screens.
Independent validation is required.

The fixed blend accounts for much of the improvement.
The incremental benefit from dynamic adaptation is modest.

AssayFormer produced one additional hit relative to the
previous committed GPT-OSS experiment. Exact baseline
reproducibility requires further investigation.

## Loss analysis

Five screens underperformed standard HSA:

- 1900: -5 hits
- 1905: -3 hits
- 2404: -1 hit
- U_1735_dec: -2 hits
- U_2423_merged: -1 hit

The five losses total 12 hits. The ten winning screens
contribute 55 additional hits.

Round-level diagnostics are saved in:
results/loss_diagnostics_by_round.csv

Previous-batch AUC measures ranking quality conditional on
the selected and measured genes. It may not reliably predict
future top-ranked hit discovery.

The exact executed v1 runner is preserved without modification.
