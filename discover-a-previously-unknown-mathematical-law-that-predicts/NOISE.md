# Can shared measurement noise change the gain on the real tracks?

Take the exact test and reserve origins of the primary field-versus-local comparison. Perturb every recorded position with an isotropic Gaussian offset, independent across fixes, with per-axis standard deviations of 10, 50 and 100 metres. Use the spherical exponential map. Recalculate all local, prefix and return features for each noisy track. Keep development coefficients fixed. Use 16 realizations, paired across noise levels.

For a single prediction compare three different scoring targets.

* **Shared** uses the perturbed displacement, so the current predictor and target share the same offset at the start of the displacement.
* **Split** uses the same perturbed endpoint, but the starting fix receives an independent draw with the same distribution. Input features and forecasts stay identical. This breaks the correlation of added start errors without changing either marginal noise distribution.
* **Recorded** uses the original recorded displacement as the target. These data can already contain measurement error. The recorded trajectory is a reference for this perturbation experiment, never a known true path.

For each contrast average the 16 paired losses within track before using the original table and cluster weights and resampling clusters. Also report the paired difference between shared and split gains, and the variation across complete draws. Perturbation does not establish how large the actual errors were. This diagnostic tests sensitivity of the original seven-term rule, without refitting for the new noise regime.

## The same predictions can look better simply because the start error is shared

Changing only the added start error in the scoring target changes the apparent advantage of the return predictor. The table gives reductions in squared directional error relative to the local comparator. Brackets are 95% cluster bootstrap intervals for the paired difference.

| Added error per axis | Group | Shared | Split | Recorded | Shared minus split [95% interval] |
|---|---|---:|---:|---:|---:|
| 10 m | Test | +0.03539 | −0.00542 | +0.00475 | +0.04081 [0.01380, 0.08122] |
| 10 m | Reserve | +0.03508 | +0.00796 | +0.01629 | +0.02712 [0.01533, 0.04227] |
| 50 m | Test | +0.04378 | −0.04794 | −0.03597 | +0.09172 [0.04149, 0.15792] |
| 50 m | Reserve | +0.03812 | −0.04640 | −0.02996 | +0.08453 [0.05076, 0.12572] |
| 100 m | Test | +0.04511 | −0.07654 | −0.06467 | +0.12165 [0.06419, 0.19361] |
| 100 m | Reserve | +0.04080 | −0.08636 | −0.06689 | +0.12716 [0.08081, 0.18131] |

![Gain for different target error assumptions](figures/error.png)

At 10 m the standard deviations across 16 draws of the shared-minus-split difference were 0.00224 and 0.00152. Both split intervals included zero, though 19/25 and 20/27 individual clusters still favored the field. The means are very sensitive to losses on short-step tracks.

**Exploratory follow-up.** Split tracks into bands using the ratio of the unperturbed calibration median step to the added error. At 10 m per axis, for medians at least 200 m, the split gain remained +0.03294 [0.01408, 0.05637] in test and +0.02000 [0.00919, 0.03264] in reserve. These bands included 64 and 102 tracks, respectively. For medians under 10 m the split gains were −0.13858 and −0.16325, with just four clusters and one cluster respectively. The point is sensitivity to scale. The bands do not estimate a universal cutoff.

When the measured position is displaced east of the animal, both the historical bearings and next measured step will tend to point west. This affects the target even if the animal does nothing. Breaking only the *added* shared error shows the direction and possible scale of this bias. The original error is still common to both targets. No correction for it is possible from this experiment alone. Independent fixes at the same instant or a validated observation model would provide a stronger check.

[Design before perturbation](https://github.com/Krishiv-Thakuria/wonder/commit/85e18ed) · [Test](results/test_noise_stats.csv) · [Reserve](results/reserve_noise_stats.csv) · [Test bands](results/test_noise_bands.csv) · [Reserve bands](results/reserve_noise_bands.csv)

```sh
python fetch.py test reserve
python noise.py
python noise_bands.py
python plot_noise.py
```
