# Does the direction of time matter?

Each displacement in this test has two predictions. For the forward prediction the start is known. For the reverse prediction the end is known and the entire time series runs backward. The latter is a diagnostic that would use the future in real time. It cannot be deployed for forecasting.

Keep only identical index pairs available both ways in the middle third of a track. Estimate scale, cadence, mean persistence and the switching process on the corresponding outer third. Start the state filter at that end. Require at least 30 matched pairs. Reuse the same development coefficients in both directions. The exact pair matching controls for different missing-fix patterns. The two tangent planes differ slightly on Earth. Cadence and estimated statistics can differ between ends.

| Source | Pairs | Field gain forward / backward | Extra gain over strong forward / backward | Forward minus backward extra gain [95% interval] |
|---|---:|---:|---:|---:|
| [Test](results/test_reversal_stats.csv) | 183,104 | 0.02249 / 0.02750 | 0.00774 / 0.01370 | −0.00596 [−0.01144, −0.00104] |
| [Reserve](results/reserve_reversal_stats.csv) | 334,135 | 0.02270 / 0.03719 | 0.01001 / 0.01476 | −0.00475 [−0.01307, 0.00207] |
| [Carnivores](results/carnivores_reversal_stats.csv) | 840,371 | 0.03452 / 0.03452 | 0.01170 / 0.01069 | +0.00101 [−0.00271, 0.00451] |

**Forward prediction has no consistent advantage.** The new direction term can also help reconstruct how an animal arrived. For the extra daily terms the corresponding differences were +0.00273, −0.00066 and +0.00174. Only the carnivore interval excluded zero. We made many exploratory comparisons. Individual intervals are descriptive.

Reversing a path preserves geometry, many kinds of autocorrelation, observation error at shared endpoints and patterns of confinement. It can also preserve biologically meaningful regularity such as travel on recurrent routes. This comparison cannot establish that a process is reversible, or exclude memory. It undermines an argument that forecast gains alone reveal a preferred direction of time. In the source tables the comparisons of columns ending in `_memory`, `_spatial` and `_daily` subtract gains. The `relative` column for these rows has no simple error-rate interpretation.

Use the [same tracking sources](README.md) and [carnivore credits and caveats](MIXTURE.md) as in the other transfer tests.

```sh
python fetch.py test reserve
python external_fetch.py carnivores
python reversal.py
```
