# Fixed-Weight Rank Fusion Sensitivity Analysis

## Objective

Evaluate whether Adaptive HSA outperforms alternative
constant percentile-rank blending weights.

This experiment extends the original Adaptive HSA
development evaluation without changing the adaptive
algorithm or its hyperparameters.

## Experimental design

- 15 previously examined AssayBench development screens.
- Original matched GPT-OSS warm starts.
- Identical frozen AssayFormer checkpoint.
- Identical historical banks.
- Seven numerical acquisition rounds.
- 14,650 actual selections per method.
- Fixed HSA weights of 0.25, 0.50, 0.75 and 0.90.
- 45 new fixed-weight campaigns.
- 15 fixed-75 reproducibility replays.
- Existing Adaptive HSA results reused.
- No new paid API calls.

## Results

| Method | Total hits | Mean recall | Publication-weighted recall |
|---|---:|---:|---:|
| Fixed 25% | 1542 | 26.9685% | 28.41% |
| Fixed 50% | 1544 | 26.3080% | 27.71% |
| Fixed 75% | 1541 | 26.0416% | 27.36% |
| Fixed 90% | 1537 | 26.0400% | 27.31% |
| Adaptive HSA | 1552 | 26.4074% | 27.86% |

## Reproducibility

The fixed-75 control reproduced the original hit counts
and exact ordered selection hashes on all 15 screens.

## Findings

Adaptive HSA produced the highest total hit count.

However, the 25% HSA fixed blend achieved the highest
screen-weighted and publication-weighted recall on
the development cohort.

This motivates a follow-up evaluation of the selected
fixed-25 comparator on the broader validation and
external cohorts.

## Limitations

- Previously examined development screens.
- Exploratory rather than confirmatory evaluation.
- Fixed weights were compared on the same development set.
- The highest-performing development weight may not
  generalize to other biological screens.
- Exact reproduction of the fixed-75 control does not
  independently prove exact adaptive trajectory reproduction.

## Reproducibility artifacts

The executed runner, all 60 newly executed campaign
records, paired results, control reproduction checks,
summary statistics and provenance are included.
