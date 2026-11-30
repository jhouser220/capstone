# Adaptive HSA — Posterior and Warm-Start Robustness

## Objective

Evaluate the robustness of fixed and adaptive rank
blending between AssayFormer and Historical Subspace
Adaptation (HSA) across initial gene selections and
HSA posterior sampling randomness.

## Experimental design

- 20 AssayBench paper-validation screens
- 10 biological publications
- Five matched random warm-start seeds (0-4)
- Two HSA posterior draws (0 and 1)
- Three methods: HSA, Fixed Blend, Adaptive HSA
- 600 matched campaigns
- 200 campaigns per method
- 1,000 gene selections per campaign
- Three matched random warm-start rounds
- Seven subsequent numerical acquisition rounds
- Frozen Adaptive HSA v1 parameters
- Identical historical banks and AssayFormer checkpoint
- No new LLM inference calls

## Posterior sampling alignment

The experiment uses both pinned posterior draws from
Odysseus's HSA numerical implementation:

- Draw 0: 2026101701
- Draw 1: 2026101702

The 300 existing draw-0 campaigns were reused.
An additional 300 draw-1 campaigns were executed.

## Final combined results

| Method | Total hits | Mean recall | Mean EF |
|---|---:|---:|---:|
| HSA | 56800 | 24.83% | 5.2509 |
| Fixed Blend | 57343 | 25.39% | 5.3682 |
| Adaptive HSA | 57352 | 25.46% | 5.3837 |

Each method received exactly 200,000 gene selections.

Adaptive HSA versus HSA:

- 552 additional hits
- Approximately 0.97% relative hit improvement
- +0.6280 percentage-point mean recall improvement
- Positive aggregate hit and recall improvement
  across all ten seed-draw combinations

Fixed Blend versus HSA:

- 543 additional hits
- +0.5548 percentage-point mean recall improvement

Adaptive HSA versus Fixed Blend:

- 9 additional hits
- +0.0733 percentage-point mean recall improvement

## Statistical analysis

Repeated seeds and posterior draws are averaged
within screens. Related biological screens are
clustered by publication.

| Comparison | Screen-weighted p | Publication-weighted p | Publication Holm-adjusted p |
|---|---:|---:|---:|
| Adaptive HSA vs HSA | 0.0117 | 0.0312 | 0.0820 |
| Fixed Blend vs HSA | 0.0117 | 0.0273 | 0.0820 |
| Adaptive HSA vs Fixed Blend | 0.4414 | 0.3867 | 0.3867 |

Publication-weighted recall improvements and approximate
95% publication-cluster bootstrap confidence intervals:

| Comparison | Improvement (pp) | 95% CI (pp) |
|---|---:|---:|
| Adaptive HSA vs HSA | 0.9655 | [0.2453, 1.8127] |
| Fixed Blend vs HSA | 0.8076 | [0.2440, 1.4381] |
| Adaptive HSA vs Fixed Blend | 0.1579 | [-0.0350, 0.4110] |

The analysis also includes Holm-adjusted screen-weighted
p-values in the saved statistical results CSV.

## Interpretation

Both blending approaches consistently improve aggregate
recall relative to standard HSA in this evaluation.

Both achieve nominal statistical significance in
publication-weighted comparisons against HSA, but
neither retains significance under the publication-
weighted Holm adjustment across three comparisons.

Adaptive HSA achieves the highest aggregate recall,
but superiority over fixed blending is not established.

Fixed blending accounts for 543 of the 552 additional
hits observed for Adaptive HSA relative to HSA.
This is a descriptive contrast, not a causal attribution.

The strongest supported methodological contribution
is therefore rank blending between AssayFormer and HSA,
with adaptive weighting as an exploratory extension.

## Limitations

- 600 campaigns represent 20 biological screens
  from 10 publications, not 600 independent experiments.
- Hit totals count discoveries across repeated campaigns,
  not unique biological discoveries across all campaigns.
- Random warm starts differ from the team's original
  LLM-assisted acquisition protocol.
- The validation cohort was separate from Adaptive HSA
  development but not necessarily untouched by prior
  team research or source-model development.
- Statistical analyses are exploratory.
- Additional independent biological validation would
  strengthen generalization claims.

## Reproducibility

The exact executed runner, matched warm starts,
individual draw-1 campaigns, combined results,
weight histories, statistical comparisons and
experimental provenance are preserved in this folder.

The original draw-0 experiment is available in
../robustness/.

The original Adaptive HSA v1 implementation remains
unchanged in the parent directory.
