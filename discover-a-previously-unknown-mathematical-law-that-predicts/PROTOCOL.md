# Frozen validation plan

This protocol is for two previously unanalysed groups of MoveBench tables. Downloads can be in progress for any group. Only the 49 development tables inform model selection, including the exploratory screen and coefficients. I will use one commit for both tests. I will report failures and assess the scope of the claim without changing the decision rules after seeing results.

## Target and cohort

Predict the east/north unit vector of the next recorded displacement. A repeated fix has target zero. Score squared Euclidean error (smaller is better). This targets the conditional first circular moment, including its magnitude as a measure of directional confidence. It is not a full displacement or joint distribution score. Constant guesses of zero and of the calibrated mean turn cosine times the previous heading are the isotropic and correlated-walk references. The switching benchmark is a two-state length and turn hidden Markov model fit on the initial third of each track.

Infer cadence in the first third from the modal quarter-hour bin and its median interval. Require at least 90 unique timed fixes, 30 usable prefix steps, 20 prefix turn pairs, a positive prefix median step, and 30 forecast origins after the prefix. Require three past steps and the next step within 20% of cadence, both individually and at their target offsets from the origin. No interpolation. Take the nearest known location within a quarter of each older target lag. A missing or coincident historical bearing contributes zero. Days mean elapsed periods of 86,400 seconds. These estimates condition on the availability of future observations.

## Equation and comparators

Write u for the latest heading, m for the mean turn cosine from the calibration prefix, s for the median prefix step length, z = (latest length − s)/(latest length + s), and c for the mean cosine of the two latest turns. Let r_k be the displacement back toward the recorded position k nominal steps ago in the current tangent plane. Define

    B = (1 − m)² / 8 × sum over k = 2,4,...,256 of
        unit(r_k) / (1 + |r_k| / (s sqrt(k)))

    field = clip[(a + b m + c₁ z + c₂ c + c₃ m c + c₄ m z) u + h B]

Clip radially to the unit disk. The square root is a plausible diffusive reference length. Equal weights across doublings give similar emphasis to widely separated time scales. Both are hypotheses. This formula does not imply diffusion, a unique exponent or conscious memory. The factor (1 − m)² downweights returns on tracks that are already strongly persistent. It was motivated by a development interaction, with the square chosen for simplicity and a nonnegative weight.

The local model refits the six terms along u without B. The strong model additionally uses the switching forecast, bearings toward the fixed prefix center and trailing 8, 32 and 128 interval centers, and distance-weighted versions of the three moving bearings. Stack adds B to strong and refits. Each linear model uses weighted least squares with ridge 0.0001 on the development set. See predictors.py and coefficients.json. Only the individual prefix statistics and HMM parameters are estimated within a new track.

## Decision rule

Use disjoint test and reserve groups, with the same rules in both. Give equal weight to origins within a track, tracks within a table, tables within a source/species cluster and finally clusters within a group. The cluster is the inference unit. Report paired mean losses, 95% percentile intervals from 20,000 cluster bootstrap resamples and exact two-sided sign tests on nonzero paired improvements. Intervals describe mean uncertainty and sign tests address the frequency of improvement. Neither treats successive fixes as independent.

The two primary contrasts are field versus local, and stack versus strong. To call a contrast replicated require a positive mean gain, positive lower interval bound and two-sided sign test p < 0.025 (two contrasts) **in each group**. Report the individual field against correlated and switching walks too. Report incidence and heterogeneity by taxon. Limited power or concentration of gains in a few clusters matters even if the point estimate is large.

Secondary checks include the 24-hour change in past bearings (diel vs field, all vs stack), distance-free and alternative distance and lag exponents, removing the two most recent anchors, doubling cadence, leaving a full step between predictors and response, and restricting to steps over 100 m. The future-length restriction is only a diagnostic. Use the primary coefficients for sensitivity runs. The alternative kernel models each have their own frozen development coefficients. No uniqueness claim based on a small difference among kernels. Simulations and more flexible predictors are additional stress tests. All secondary analyses are descriptive.
