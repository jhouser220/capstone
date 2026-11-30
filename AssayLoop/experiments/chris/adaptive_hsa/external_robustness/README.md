# External validation of Adaptive HSA

## Research objective

Evaluate the generalizability of frozen Adaptive HSA v1
against standard HSA and fixed percentile-rank blending
on external biological screens.

## Experimental design

- 10 reconstructed external screens from 6 publications.
- 20 previously evaluated AssayBench validation screens.
- 5 matched random warm-start seeds.
- 2 pinned HSA posterior draws.
- 3 methods.
- 1,000 selections per campaign.
- 300 new external campaigns.
- 900 combined robustness campaigns.
- Identical frozen AssayFormer checkpoint.
- Identical zero-mean historical subspace convention.
- No adaptive hyperparameter changes.
- No historical donor publication overlap.
- No benchmark publication overlap.

## Combined results

| Method | Total hits | Mean recall |
|---|---:|---:|
| HSA | 80804 | 24.93% |
| Fixed Blend | 81693 | 25.42% |
| Adaptive HSA | 81741 | 25.50% |

Adaptive HSA produced 937 additional hits relative
to standard HSA across repeated campaigns.

Publication-weighted recall improvement:
+0.7539 percentage points.

Publication-weighted exact sign-flip p-value:
0.0026.

Holm-adjusted publication-weighted p-value:
0.0079.

Unadjusted publication-cluster bootstrap 95% CI:
+0.2816 to +1.3281 percentage points.

## External-only results

| Method | Total hits | Mean recall |
|---|---:|---:|
| HSA | 24004 | 25.13% |
| Fixed Blend | 24350 | 25.49% |
| Adaptive HSA | 24389 | 25.57% |

Adaptive HSA improved aggregate hits and mean recall
over HSA across all ten seed-draw combinations.

Five of six external publications improved.

External-only Holm-adjusted publication p-value:
0.1875.

## Fixed blend comparison

Adaptive HSA produced 48 additional hits over
Fixed Blend across the combined evaluation.

The incremental improvement was not statistically
significant (Holm-adjusted p = 0.1986).

The evidence supports blending relative to HSA,
but does not establish superiority of dynamic
weighting over fixed blending.

## Limitations

- 900 campaigns represent repeated simulations across
  30 biological screens, not 900 independent screens.
- External targets are public-data reconstructions,
  not necessarily identical to the team's frozen targets.
- Wilson, Nguyen and Samelson have minor reconstruction
  differences documented in the verification tables.
- Schukken was excluded because of target ambiguity.
- Description embeddings were newly generated using
  text-embedding-3-small.
- Warm starts are random rather than genuine LLM proposals.
- The combined analysis is secondary and incorporates
  previously examined benchmark results.
- Bootstrap confidence intervals are unadjusted.
- Historical bank mean vectors are zeroed to preserve
  the earlier validation protocol.

## Reproducibility

The executed runner, preflight, embedding preparation,
300 individual external campaign records, statistical
analysis, matched warm starts, saved embeddings and
provenance are included.

Historical bank binaries and raw biological datasets
are not duplicated here. Bank construction uses the
existing frozen template. External data reconstruction
is documented in the earlier external7_rebuild notebook.

All external campaign computation was performed
without additional LLM or embedding API calls after
embedding preparation.
