# Can shared measurement noise change the gain on the real tracks?

Take the exact test and reserve origins of the primary field-versus-local comparison. Perturb every recorded position with an isotropic Gaussian offset, independent across fixes, with per-axis standard deviations of 10, 50 and 100 metres. Use the spherical exponential map. Recalculate all local, prefix and return features for each noisy track. Keep development coefficients fixed. Use 16 realizations, paired across noise levels.

For a single prediction compare three different scoring targets.

* **Shared** uses the perturbed displacement, so the current predictor and target share the same offset at the start of the displacement.
* **Split** uses the same perturbed endpoint, but the starting fix receives an independent draw with the same distribution. Input features and forecasts stay identical. This breaks the correlation of added start errors without changing either marginal noise distribution.
* **Recorded** uses the original recorded displacement as the target. These data can already contain measurement error. The recorded trajectory is a reference for this perturbation experiment, never a known true path.

For each contrast average the 16 paired losses within track before using the original table and cluster weights and resampling clusters. Also report the paired difference between shared and split gains, and the variation across complete draws. Perturbation does not establish how large the actual errors were. This diagnostic tests sensitivity of the original seven-term rule, without refitting for the new noise regime.
