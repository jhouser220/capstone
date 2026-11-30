# Frozen Adaptive HSA v1 — Additional-Screen Validation

## Objective

Evaluate whether the frozen Adaptive HSA v1 method
generalizes beyond its original 15 development screens.

## Experimental design

- 20 AssayBench paper-validation screens
- Frozen Adaptive HSA v1 parameters
- Three matched random warm-start batches
- Seven subsequent numerical acquisition rounds
- 1,000 gene selections per screen
- 20,000 gene selections per method
- 80 total campaigns
- No new LLM calls
- No adaptive hyperparameter changes

The candidate universe is identical to the original
development experiment: 21,147 genes.

All 20 screens passed the implemented development
publication, historical donor publication, and cached
embedding eligibility checks.

## Results

| Method | Hits | Mean recall | Mean EF |
|---|---:|---:|---:|
| AssayFormer | 5304 | 22.70% | 4.8010 |
| HSA | 5705 | 25.31% | 5.3523 |
| Fixed Blend | 5756 | 25.67% | 5.4283 |
| Adaptive HSA | 5760 | 25.74% | 5.4442 |

Adaptive HSA versus standard HSA:
- 55 additional hits
- 0.96% relative hit improvement
- 0.4346 percentage-point mean recall improvement
- 14 wins, 1 tie, 5 losses

Adaptive HSA versus fixed blend:
- 4 additional hits
- 8 wins, 4 ties, 8 losses

Publication-weighted mean recall:
- AssayFormer: 16.30%
- HSA: 19.83%
- Fixed Blend: 20.29%
- Adaptive HSA: 20.47%

## Combined descriptive findings

Across the 15-screen GPT-OSS development experiment
and 20-screen random-start validation experiment,
Adaptive HSA produced 98 additional hits relative
to standard HSA, with 24 wins, 1 tie and 10 losses.

The cohorts use different warm-start protocols and
should be reported separately in primary analyses.

## Interpretation and limitations

Adaptive HSA shows descriptive improvements over
standard HSA in both cohorts.

Most of the improvement is attributable to rank
blending, with a smaller incremental improvement
from dynamic adaptation.

Validation uses one random warm-start seed per screen.
Several screens share biological publications.
The cohort was separate from adaptive development
but was not necessarily untouched by earlier team
research or source-model development.

Statistical robustness, repeated-seed evaluation,
and additional independent validation remain necessary.

Historical banks are not duplicated in this archive.
They can be reconstructed by the validation runner
using the original reproduction bundle.
