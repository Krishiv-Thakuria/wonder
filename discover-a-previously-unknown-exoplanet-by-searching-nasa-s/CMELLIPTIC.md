# Can a more flexible orbit predict the three difficult CM Draconis visits?

I am using the [three visits identified by the timing test](CMSHARE.md) as an extrapolation challenge. Fit the remaining 14 visits without any data from sectors 16, 26 or 86, including their stellar brightness calibrations. Predict the omitted visits with the same trajectory, radius and stellar model. As a second check, omit each one separately. Include sector 56 separately as an easier comparison and fit all 17 for reference. This is a retrospective test. The target, event windows and starting ranges were chosen after inspection of the full series.

## Procedure before reading the omitted scores

* Use the same two-minute aperture measurements and neighboring-cycle correction as the [primary simple trajectory](CMQUIET.md). Compare three [published models of the two stars](CMRADIUS.md). Estimate the brightness fractions and limb darkening from the median fitted stellar eclipse parameters in retained sectors.
* Integrate a massless body around both stars and keep the binary clock fixed. For each arrival time evaluate the two stellar centers and the planet at slightly different times according to their line-of-sight distances from the barycenter. The planet is roughly a light minute ahead of the binary at conjunction. This refinement alone cannot account for the delay suggested by sector 26. The method ignores the depths of the stellar photospheres and treats the observed binary epoch as the geometric reference.
* Fit a nearly circular path allowing its orientation to change, with eight starting points. Then free the two initial orbit shape coordinates with a squared penalty on each scaled by 0.02. These are approximate eccentricity components in the initialization, not measured eccentricities. Start from the three best restricted paths and four shape perturbations. The penalty is a modeling choice to suppress extreme extrapolations. Choose separate winners on the retained data for each stellar geometry and model.
* Use three subexposures while fitting. Evaluate with seven, using repeated numerical propagation for the photon delay. Check that this agrees with the faster local approximation within 0.1 parts per million in predicted light. Report all six results, including failures. A positive gain beats the local line fitted to each interval. The key test is whether all three omitted visits favor the same model with no individual timing adjustment.

Use the working files and compiled integrator for [the alternate geometries](cmcrossing.py). The [training program](cmelliptic.py) writes the fitted states without scoring the omitted visits. Run the evaluation separately.

    python cmelliptic.py
    python cmelliptic.py --evaluate

## The difficult visit is still sector 26

**Every model missed sector 26.** All six improved on the straight-line reference in sectors 86 and 56 when those visits were left out. The revised orbits often improve the prediction in sector 16. More flexibility and a photon delay do not resolve the main discrepancy.

I published [all 270 fits](https://github.com/Krishiv-Thakuria/wonder/blob/c00b7f2cc375de03826f6b8522feb2c9101f42a5/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/cmelliptic.csv) before running the [comparison procedure](https://github.com/Krishiv-Thakuria/wonder/tree/7a174043275d08aeab9a3df06ff5f60cd6fa5bcd/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). None reached the optimizer limit. The largest light-travel approximation error on the 36 selected paths was 0.0017 ppm or less. This tests the calculation, not its assumptions.

### Omit the three visits at once

| Stellar geometry | Initial shape | Sector 16 | Sector 26 | Sector 86 |
|---|---|---:|---:|---:|
| KY | Restricted | +4.7 | −27.9 | +11.9 |
| KY | Flexible | +29.9 | −42.6 | +11.9 |
| Martin | Restricted | +17.7 | −42.2 | +7.1 |
| Martin | Flexible | +17.2 | −40.7 | +9.5 |
| Morales | Restricted | −0.7 | −33.9 | +9.0 |
| Morales | Flexible | +22.5 | −43.7 | +8.9 |

Omitting each separately gives ranges of −22.9 to +12.7 in sector 16, −51.8 to −35.8 in sector 26 and +8.0 to +12.9 in sector 86. All six separate sector 56 predictions score between +32.3 and +37.8. These gains are changes in a robust objective, not signal-to-noise ratios. [All predictions by visit](cmellipticvisits.csv)

### How a fit absorbs the discrepancy

As a follow-up I measured the time above a 700 ppm modeled loss on a one-minute grid for each crossing. When sector 26 is omitted by itself, all six selected fits predict **295–319 minutes** in the early crossing of the second star. When all visits are included, this duration falls to **105–154 minutes**. The later crossing on that star shortens from 74–83 minutes to 47–56. The first star's modeled crossing coincides with a masked stellar eclipse and is not scored in this test. The [inside-eclipse check](CMRISE.md) was inconclusive.

Across all 45 starts trained without sector 26 alone and 45 trained without all three visits, *both* scored intervals of sector 26 disfavor every model. When including the visit in training, both intervals favor all 45 solutions. The multiple starts are highly correlated. These are fitting diagnostics. The data still do not justify treating the resulting timing predictions as exact.

[Starting states compared](cmbranch.csv) · [Intervals above 700 ppm](cmbranchedges.csv) · [Two-minute profiles](cmbranchlight.csv) · [Follow-up code](cmbranch.py)

    python cmbranch.py
