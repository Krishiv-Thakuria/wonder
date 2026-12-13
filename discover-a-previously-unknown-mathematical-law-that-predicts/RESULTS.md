# Older positions predict next-step heading in unseen studies

The two pre-specified comparisons replicated across 1,252,511 forecasts in 465 tracks from 90 tracking tables. The holdouts include 70 distinct taxon labels, one of them at family level. They span 52 clusters linked by study source or species. Counts refer to qualifying tracks and tables, not to the full release. Each track contributed an initial calibration third before forecasting.

The [protocol and coefficients](https://github.com/Krishiv-Thakuria/wonder/tree/eb058394a74604f14b6967d3e4c68ec36b5f17fb/discover-a-previously-unknown-mathematical-law-that-predicts) were fixed before either group was evaluated.

## What changed

The predictor combines speed relative to the animal's median, recent turns, typical persistence and a weighted average of directions back to earlier locations. Farther points get less weight relative to a reference distance that grows as the square root of elapsed steps. Each doubling of elapsed time receives equal initial weight.

Using the notation in [PROTOCOL.md](PROTOCOL.md), the rounded stand-alone equation is

    predicted heading vector =
      clip[(0.066 + 0.699 m + 0.188 z + 0.093 c + 0.270 m c + 0.083 m z) u + 0.709 B]

The prediction is a vector inside the unit disk. Its length represents directional concentration. Scoring uses squared error to the observed displacement direction. This predicts a conditional mean direction and strength, not coordinates, travel distance or the full distribution of angles.

| Comparison | Group | Mean reduction [95% interval] | Relative | Clusters better | Sign test p |
|---|---|---:|---:|---:|---:|
| Return term vs local motion | Test | 0.03331 [0.02169, 0.04601] | 3.58% | 22/25 | 0.00016 |
| Return term vs local motion | Reserve | 0.03266 [0.02278, 0.04289] | 3.55% | 23/27 | 0.00031 |
| Return term added to strong | Test | 0.01256 [0.00510, 0.02022] | 1.39% | 20/25 | 0.00408 |
| Return term added to strong | Reserve | 0.01512 [0.00999, 0.02042] | 1.69% | 24/27 | 0.00005 |

All terms in each nested comparison were re-estimated on the development data. The strong model includes local motion, a two-state switching forecast and directions to fixed and moving centers. The seven-term stand-alone model improved by 5.54% and 5.11% over correlated walks and 3.59% and 3.09% over switching walks. Its advantage over the **whole** strong model was less certain. The clearest evidence is for adding the new term. See the [test](results/test_inference.csv) and [reserve](results/reserve_inference.csv) estimates.

![Pre-specified and diagnostic comparisons](figures/transfer.png)

## Where it fails

* Doubling the observation interval preserved a gain, as did requiring the last three displacements to exceed 100 m. Restricting the future displacement as well is an after-the-fact diagnostic only.
* A **gap** was different. Predicting the step after next without refitting increased strong-model error by 0.01238 and 0.01028. In each group only five clusters improved. The rule is specific to the horizon tested. This result leaves both observation artifacts and decay of directional information in play.
* The fitted square-root radius did not reliably beat constant or linearly growing radii. Multiple parameter combinations perform similarly. An exponent is not identified by this experiment.
* Improvement is heterogeneous. Giving tables equal weight within each taxon, the field beat local motion for 63 of 70 taxon labels. Adding it to strong helped 58 of 70. Some mammal studies and the terrestrial reptiles show little incremental value. The grouping is a conservative practical choice, not a phylogenetic model or a guarantee of independent field conditions.

![Differences across tracking tables](figures/taxa.png)

## Verification

The separate implementation below uses 3D Earth coordinates, Cartesian projections and midpoint indexing. It reproduced every main test and reserve forecast count and agreed on the per-track mean local and field errors within 4 × 10⁻⁹. This is an internal coding check. Independent investigators should also check the data, models and results.

```sh
python independent.py test reserve
python plot_results.py contrasts taxa
```
