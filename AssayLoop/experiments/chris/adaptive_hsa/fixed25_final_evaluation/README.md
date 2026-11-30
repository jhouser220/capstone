# Final Adaptive HSA Fixed-Weight Evaluation

## Objective

Determine whether the fixed HSA weight that achieved
the highest development recall generalizes to the
benchmark validation and external biological cohorts.

The adaptive algorithm remains frozen.

## Method

AssayFormer and HSA predictions are converted to
percentile ranks and combined using:

score = w * HSA_rank + (1 - w) * AF_rank

Fixed comparators use constant weights.

Adaptive HSA adjusts the relative weight using
previous measured-batch predictive AUC, reliability
shrinkage, and bounded log-odds updates.

## Experimental design

- 30 biological screens from 16 publications.
- 20 AssayBench validation screens.
- 10 reconstructed external screens.
- Five matched random warm-start seeds.
- Two pinned HSA posterior draws.
- Four methods.
- 300 campaigns per method.
- 900 previously completed campaigns reused.
- 300 new fixed-25 campaigns.
- 1,200 total robustness campaigns.
- 1,000 gene selections per campaign.
- Identical checkpoint, embeddings and historical banks.
- No adaptive hyperparameter changes.
- No additional paid API calls.

## Final combined results

| Method | Total hits | Mean recall | Publication-weighted recall |
|---|---:|---:|---:|
| HSA | 80804 | 24.9306% | 19.8335% |
| Fixed 25% | 80421 | 24.8416% | 19.7021% |
| Fixed 75% | 81693 | 25.4190% | 20.4680% |
| Adaptive HSA | 81741 | 25.4972% | 20.5874% |

Adaptive HSA achieved the highest total hits,
screen-weighted recall and publication-weighted recall
among the four evaluated methods.

Additional hits relative to:

- HSA: +937
- Fixed 75%: +48
- Fixed 25%: +1320

Hit differences are summed across repeated simulated
campaigns, not distinct biological discoveries.

## Adaptive HSA versus Fixed 25%

| Cohort | Additional hits | Mean recall difference | Publication recall difference |
|---|---:|---:|---:|
| Benchmark | +586 | +0.4807 pp | +0.8445 pp |
| External | +734 | +1.0055 pp | +0.9535 pp |
| Combined | +1320 | +0.6556 pp | +0.8853 pp |

Adaptive HSA outperformed Fixed 25% on:

- 22 of 30 biological screens.
- 11 of 16 publications.
- All 10 external screens.
- All 6 external publications.
- All 10 seed-draw combinations in aggregate
  hits and mean recall.

## Statistical analysis

Combined publication-weighted exact sign-flip test:

- Adaptive versus Fixed 25%: p = 0.0392.
- Holm-adjusted across cohort tests: p = 0.0938.
- Unadjusted publication bootstrap 95% CI:
  +0.1464 to +1.8393 percentage points.

The primary combined comparison is nominally
significant, but does not retain significance after
Holm correction across the three cohort analyses.

Previously reported three-method combined analysis:

- Adaptive versus HSA: adjusted p = 0.0079.
- Fixed 75% versus HSA: adjusted p = 0.0162.
- Adaptive versus Fixed 75%: adjusted p = 0.1986.

These previous adjusted p-values belong to the earlier
900-campaign analysis. They are not a joint correction
over all four methods or all research experiments.

## Scientific interpretation

The fixed 25% configuration achieved the highest
development mean recall but underperformed Adaptive
HSA on the broader evaluation.

This demonstrates that selecting constant weights
based on development performance can fail to generalize.

Adaptive percentile-rank fusion is a competitive
extension of HSA. Blending provides substantial
evidence of benefit relative to HSA, while the
incremental value of dynamic weighting over the
stronger fixed-75 comparator remains inconclusive.

## Limitations

- Repeated campaigns are not independent biological
  experiments.
- Evaluation cohorts were previously examined for
  other comparisons.
- Fixed 25% was selected using development recall.
- External targets are public-data reconstructions.
- Random warm starts differ from genuine LLM proposals.
- Historical bank means follow the zero-mean
  convention of the earlier validation experiments.
- Bootstrap confidence intervals are unadjusted.
- No direct matched comparison with Jeff's
  reciprocal-rank fusion implementation.
- Results do not establish universal superiority
  of adaptive weighting.

## Reproducibility artifacts

The exact executed runner, 300 new campaign records,
combined 1,200-campaign table, matched warm starts,
weight histories, statistical results, publication
comparisons and asset provenance are included.

The original frozen Adaptive HSA implementation
remains unchanged.
