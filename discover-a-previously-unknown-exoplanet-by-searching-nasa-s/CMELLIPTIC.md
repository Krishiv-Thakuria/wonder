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
