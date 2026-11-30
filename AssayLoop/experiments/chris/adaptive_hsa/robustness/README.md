# Adaptive HSA — Five-Seed Robustness Evaluation

## Objective

Evaluate whether the frozen Adaptive HSA v1 extension
is robust to different initial gene selections.

## Experimental design

- 20 AssayBench paper-validation screens
- 10 biological publications
- Five matched random warm-start conditions
- Three methods: HSA, Fixed Blend, Adaptive HSA
- 300 initial gene selections over three rounds
- Seven subsequent numerical acquisition rounds
- 1,000 selections per campaign
- 300 total campaigns
- 60 previously completed seed-0 campaigns
- 240 additional campaigns
- HSA posterior draw fixed at 0
- No new LLM calls
- No adaptive hyperparameter changes

## Results

| Method | Total hits | Mean recall |
|---|---:|---:|
| HSA | 28381 | 24.79% |
| Fixed Blend | 28680 | 25.42% |
| Adaptive HSA | 28696 | 25.48% |

Adaptive HSA found 315 additional hits versus HSA.

Adaptive HSA improved mean recall against HSA in
all five warm-start conditions and against the fixed
blend in four of five.

## Statistical analysis

Repeated seeds are averaged within each screen.
Related screens are clustered by biological publication.

| Comparison | Screen-weighted p | Publication-weighted p |
|---|---:|---:|
| Adaptive HSA vs HSA | 0.0117 | 0.0195 |
| Fixed Blend vs HSA | 0.0137 | 0.0176 |
| Adaptive HSA vs Fixed Blend | 0.2363 | 0.1777 |

Publication-weighted recall improvements:

- Adaptive HSA vs HSA: +1.0686 percentage points
- Fixed Blend vs HSA: +0.9590 percentage points
- Adaptive HSA vs Fixed Blend: +0.1097 percentage points

Adaptive HSA vs HSA remains nominally significant
when excluding the previously examined seed 0
(publication-weighted p = 0.0234).

## Interpretation

Both blending approaches improve upon standard HSA
at nominal significance thresholds in this evaluation.

Dynamic adaptation achieves the highest aggregate
recall but does not establish statistically significant
superiority over fixed blending.

## Limitations

P-values are exploratory and unadjusted for multiple
comparisons. The analysis uses 10 biological publication
clusters, not 100 independent biological experiments.

Repeated hit counts are discoveries across campaigns,
not unique discoveries across the entire evaluation.

This experiment varies warm-start randomness while
holding the HSA posterior sampling draw constant.

A second posterior-draw evaluation will assess
sensitivity to HSA's internal sampling randomness.
