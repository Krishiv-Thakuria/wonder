# Do the dips change length as the stars move?

The duration estimates broadly favor a longer first crossing and a shorter second crossing by the end of the seven visits. They give limited evidence for the detailed motion. A model that gives each star its own constant crossing duration is competitive.

![CM Dra measured and predicted durations](cmstretch.png)

The [earlier forward path](cmrace_sap6.csv) was fitted to [eight visits](CMRACE.md). As the stars move across that path, the relative speed changes, even if the planet maintains its speed. From sector 76 to 85, the predicted duration at half depth changes from 50 to 68 minutes for the first star and from 57 to 44 for the second. The stars are unresolved. Their labels come from this orbit.

In sector 85 the estimates in aperture flux after neighboring-cycle correction are 60 and 36 minutes. The 24-minute difference matches the forecast, but **both dips look about eight minutes too short**. In sector 82 the first dip looks 18 minutes too short. In sector 83 the second dip can look either long or short depending on how the reference brightness is estimated.

## Compare lengths while keeping the predicted times and depths

For each crossing, stretch the predicted light loss about its half-depth midpoint before integrating over the two-minute exposures. Keep the maximum depth and the model's shape. Score the data within 100 minutes of the midpoint with a local line and the same robust loss for every trial. Exclude stellar eclipses. The time is either fixed or allowed to vary with Gaussian weights (8 minutes standard deviation, sampled every minute within ±24 minutes). The latter uses twice the log of the weighted mean of the exponential of half the score. This is a smoothing choice, without a claim that the score has a particular statistical distribution.

The two alternatives fit a common duration or a duration per star over 24 to 92 minutes in steps of two. Higher scores favor the predicted duration over the fitted alternative. These are changes in loss units. All four reductions share the same measurements.

| Light curve | Fixed time vs common | Fixed vs two | Flexible time vs common | Flexible vs two |
|---|---:|---:|---:|---:|
| Aperture with nearby cycles subtracted | +7.04 | −10.95 | +9.90 | +3.36 |
| Aperture | +7.48 | −9.00 | +5.85 | +0.49 |
| Corrected with nearby cycles subtracted | +6.52 | −12.28 | +7.97 | −3.13 |
| Corrected | +8.49 | −11.16 | +5.48 | −4.95 |

I also exchanged the predicted durations while keeping each dip's time, depth and normalized shape. For aperture data with neighboring cycles subtracted and flexible times, 319 of 65,536 arbitrary shuffles did as well as the assigned durations. Reassign the pairs to different visits while retaining the star labels and 188 of 5,040 match or exceed the original. Exchange the stars within visits and 3 of 128 do so. These comparisons are sensitive to the pairing assumption and the previous selection of the windows. No permutation result here measures the probability of a planet.

## Inject known shapes at other dates

Use aperture data without neighboring-cycle correction. This avoids a copy of the real transit entering an injected comparison through the reference. I used 95 other dates, keeping both crossings together and moving by whole stellar orbits. Each of 16,384 draws per scenario takes one date from each of seven visits. Each date gets either the exact predicted centers or one realization of independent timing errors with 8 minutes standard deviation clipped at 24 minutes. Exposures are integrated and scoring is unchanged. The simulated durations follow the prediction, share its median duration, or use its separate mean durations for the two stars.

For flexible times, the observed advantage over two best-fitting durations is just +0.49. With different constant lengths for the two stars, 4.2% of the draws without timing errors and 5.3% with timing errors meet or exceed this value. With the predicted lengths the fractions are 47.5% and 56.5%. With the **times fixed in scoring** instead, the observed difference is −9.00 and the two-constant simulation reaches it in 14.9% and 24.0% of draws. This is a small pool of repeated dates, with real stellar and instrumental variability. The simulations do not replay the initial selection.

These tests revisit previously examined measurements. The predictions, durations and baseline choices are conditional on that work. They provide no independent confirmation and leave the [sector 26 discrepancy](CMELLIPTIC.md) unresolved.

## Reproduce

Use the two-minute working files and orbit library from [the earlier comparison](CMRACE.md). Run [cmstretch.py](cmstretch.py), [cmstretchcheck.py](cmstretchcheck.py) and [cmstretchfig.py](cmstretchfig.py) in that order. For the plot alone only the per-dip table is required. Sectors 56 and 86 appear in the per-dip table for context and are excluded from the seven-visit scores.

[Scores](cmstretch.csv) · [Per dip](cmstretchparts.csv) · [Inserted cases](cmstretchcal.csv) · [Simulated comparisons](cmstretchsim.csv)
