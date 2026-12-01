# Expanded Adaptive HSA evaluation

## Experimental design

- 146 genome-scale test screens, 34 publications.
- Four methods: HSA, Fixed 25%, Fixed 75%, Adaptive HSA.
- 584 campaigns, 10 rounds of 100 selections.
- Numerical acquisition from round one; no LLM generation.
- Screen-specific library pools.
- Zero-mean historical banks.
- One acquisition seed and one posterior draw.
- Frozen adaptive algorithm.

## Reproduction

The original experiment completed successfully, but its
temporary Colab runtime files were lost.

Original reported results are retained in original_reference/.
The expanded runner was reconstructed from the original
conversation and executed with the frozen Adaptive HSA code.

The rerun reproduced 580/584 final hit counts and printed
recalls, and 574/584 printed final weights.

Original versus rerun total hits:

| Method | Original | Rerun |
|---|---:|---:|
| HSA | 7669 | 7670 |
| Fixed 25% | 7338 | 7338 |
| Fixed 75% | 7591 | 7591 |
| Adaptive HSA | 7675 | 7677 |

The adjusted publication-weighted p-value for Adaptive
versus Fixed 75% was 0.0459 originally and 0.043956
in the rerun.

All six statistical significance decisions were preserved.
No adjusted comparison reached significance in the
publication-disjoint subset.

This is near-exact numerical reproduction, not bitwise
reproduction. Original embeddings and gene selections were
unavailable for direct comparison.

## Limitations

The full expanded cohort includes previously examined
publications. The disjoint subset includes 65 screens from
19 publications outside our earlier evaluation cohorts.

Historical banks differ from Jeff's implementation.
No matched DepMap comparison was performed.

See results/reproduction_report.json for verification.
