# Are velocity correlations sufficient?

The basic simulated walks in [the first controls](README.md#falsification-by-simulation) have artificial parameters. This matched test instead asks whether the gain of the seven-term field over local motion can be reconstructed from each animal's own velocity spectrum. It covers a more restricted subset of the same observations.

For each held-out track take the longest run with consecutive intervals within 20% of the prefix cadence. Require at least 256 steps, truncate at 4,096 and round down to a convenient real FFT length. Unroll great-circle steps onto a plane by parallel transport so relative turns and lengths are preserved. Use equally spaced step indices in both the real and synthetic versions. Apply frozen coefficients, recalibrating individual persistence and median length in each path's own initial third.

1. Rotate both velocity components by the same random phase at each positive Fourier frequency, preserving the mean, the two power spectra and their cross-spectrum. This preserves circular second-order correlations and destroys much phase structure. See [Prichard and Theiler](https://doi.org/10.1103/PhysRevLett.73.951).
2. Starting with that control, alternate between rank matching the original radial step lengths and projecting the vector spectrum to the nearest common phase. Use 30 iterations and retain the exact length distribution at the last rank-matching step. This adapts ideas from [iterative surrogate methods](https://www.sciencedirect.com/science/article/pii/S0167278900000439). The final spectral match is approximate. The median relative norm discrepancy to the last spectral projection was 0.127 and 0.170 respectively.

| Group | Observed gain | Phase-only control, mean [central 95%] | Length-adjusted control, mean [central 95%] |
|---|---:|---:|---:|
| Test, 75 tracks in 11 clusters | 0.01421 | 0.00624 [−0.00177, 0.01223] | −0.00164 [−0.00526, 0.00167] |
| Reserve, 92 tracks in 16 clusters | 0.02356 | 0.01511 [0.00740, 0.02230] | 0.00366 [−0.00013, 0.00782] |

Each control has 499 draws per track. Aggregate each draw with equal source/species group weights. The one-sided Monte Carlo upper fractions with a plus-one correction are 0.004 and 0.016 for phase-only and 0.002 for both adjusted runs. These are conditional simulation summaries. They are not significance tests of the biological hypothesis. In reserve, only 9 of 16 clusters exceed their own mean phase-only gain. Part of the original advantage is reproducible under linear dependence alone. Nonstationarity, boundaries and state switching can also separate real trajectories from randomized ones.

```sh
python fetch.py test reserve
python surrogates.py
```

See [test](results/test_surrogate_stats.csv) and [reserve](results/reserve_surrogate_stats.csv). Per-track CSVs include the quality of the approximate projection.
