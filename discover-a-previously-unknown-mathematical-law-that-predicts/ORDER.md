# Does the age of a past location matter?

There are two separate choices in the eight-location rule. We sample from different ages. We also use each age to set a distance penalty. This secondary analysis changes these choices separately, fitting on development only.

**The specific assignment of radii to ages is unnecessary here.** For each of the original eight sites, first average its weight over all eight reference radii. This computes the expected vector across all 40,320 label permutations before fitting and clipping. The original minus shuffled advantage was +0.00022 [−0.00105, 0.00126] in test and −0.00091 [−0.00205, −0.00002] in reserve. Unlike a trajectory shuffle, this leaves the eight selected sites intact.

**More locations often matter more than their ordering.** For each nominal lag from 2 through 256, use the nearest position within 0.45 intervals if available. In the unordered model, average the directions with distance penalties 1/(1 + distance/radius) for radii equal to 1, 4, 16, 64 and infinitely many median steps. All five summaries have the same persistence multiplier as the original rule. Fit five coefficients together with the strong model on development. This model has more spatial coefficients than the sparse rule. It knows which locations are recent enough for the window, but not their order within it.

| Paired loss reduction | Test [95% interval] | Reserve [95% interval] |
|---|---:|---:|
| Unordered set added to strong | 0.02546 [0.01308, 0.03916] | 0.02171 [0.01368, 0.03033] |
| Unordered set instead of sparse rule | 0.01289 [0.00468, 0.02183] | 0.00659 [−0.00019, 0.01307] |
| Sparse rule added after unordered set | 0.00001 [−0.00168, 0.00159] | 0.00104 [−0.00036, 0.00268] |
| Dense inverse-age rule added after unordered set | 0.00205 [−0.00048, 0.00457] | 0.00636 [0.00280, 0.01153] |

The alternative dense rule weights available positions inversely with lag and uses the original square-root distance scale. Evidence for additional age information is mixed. Timing can still matter for particular behaviors, especially the daily comparisons. The original return term is a compact spatial summary, not a uniquely supported model of time-dependent memory.

[All test comparisons](results/test_order_stats.csv) and [all reserve comparisons](results/reserve_order_stats.csv) include the alternative exponents. The columns `bag`, `shuffled`, `sparse` and `dense` refer to the unordered set, averaged radius labels, original term and inverse-age combination respectively. Values are cluster-weighted, using the same inference code as the main analysis.

```sh
python fetch.py dev test reserve
python recency.py
```
