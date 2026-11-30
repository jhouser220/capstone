# Adaptive HSA v2 — Regularization Ablation

## Objective

Evaluate whether conservative, regularized cumulative
feedback improves upon Adaptive HSA v1.

## Method

V2 preserves the original scoring models and acquisition
protocol while replacing the accumulated log-odds updates
with a regularized cumulative average of batch-level
ranking performance.

## Experimental design

- Same 15 GPT-OSS development screens as v1
- Identical three-round warm starts
- Seven numerical acquisition rounds
- 14,650 actual gene selections per method
- No additional LLM inference

## Results

| Method | Total hits | Mean recall |
|---|---:|---:|
| AssayFormer | 1374 | 25.04% |
| HSA | 1509 | 25.67% |
| Fixed Blend | 1541 | 26.04% |
| Adaptive HSA v1 | 1552 | 26.41% |
| Adaptive HSA v2 | 1528 | 26.19% |

V2 improved upon standard HSA by 19 hits but
underperformed v1 by 24 hits.

V2 versus v1:
- 3 wins
- 5 ties
- 7 losses

V2 recovered three hits across the five original
underperforming screens but lost 27 elsewhere.

## Conclusion

More conservative adaptation did not improve overall
performance in this exploratory evaluation.

V1 remains the selected adaptive method.

These results do not establish a causal relationship
between weight flexibility and hit discovery.
