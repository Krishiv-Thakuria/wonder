# A test in archival Arizona and California measurements

[Morales et al. (2009)](https://doi.org/10.1088/0004-637X/691/2/1400) published 11,364 differential brightness measurements of CM Dra from the Four College Automatic Photoelectric Telescope in Arizona and 8,302 from Sleuth at Palomar. These telescopes observed years before TESS. I used the time columns in [Table 1](https://content.cld.iop.org/journals/0004-637X/691/2/1400/revision1/apj294891t1_mrt.txt) and [Table 2](https://content.cld.iop.org/journals/0004-637X/691/2/1400/revision1/apj294891t2_mrt.txt) to check [17 previously published projections](CMNEXT.md). I have not evaluated their fluxes at the predicted events.

The primary future model, **plane_sap6**, predicts no well-bracketed dips in these data. Four other combinations of model, date and filter qualify. The [original trajectory](CMORBIT.md) places a crossing within the Sleuth measurements. The shape and even the occurrence of a crossing so far back depend on the orbit. Do not infer absence of a planet from a null result.

| Model | Band | Orbit index | In transit | Before | After |
|---|---|---:|---:|---:|---:|
| original | Sleuth r | −222 | 29 | 44 | 5 |
| radial_sap6 | Sleuth r | −222 | 11 | 53 | 22 |
| radial_pdc6 | Arizona R | −326 | 7 | 8 | 8 |
| radial_pdc6 | Arizona I | −326 | 8 | 7 | 7 |

[Coverage](cmhistory.csv) · [Predicted times](cmhistorytimes.csv) · [Fixed test](cmoldtest.py)

## Decision before comparison

Convert published heliocentric TT dates to approximate barycentric TDB. Exclude stellar eclipse centers by 0.065 days. Require at least four samples with model attenuation of at least 500 ppm. In a ±0.155 day interval around their midpoint require five samples on either side below 10 ppm. Fit a local line plus the predicted magnitude shape to the full interval, then repeat with quadratic curvature. Report the fitted depth and the larger of a white error and two residual estimates grouped in ten-minute blocks. Sparse or correlated noise can invalidate these simple estimates.

Keep the original trajectory at Sleuth as the main comparison. Report all four. Flag for further work only if both baselines give a dimming at least four times the estimated error and adding the unscaled model decreases squared residuals for both. A flag would still require checks for unrelated variations, dependence between models and night-to-night scatter. The Arizona measurements share a night and the Sleuth predictions overlap.

    c++ -std=c++17 -O3 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmhistory.py

After saving the forecasts run `python cmoldtest.py`. The two FCAPT filters occur in successive stretches of the machine-readable table, with the start dates resetting at row 5,706. Stellar luminosities, colors and sky motion are approximated. The dynamical projection neglects changes to the stellar orbit over decades.

## Result of the frozen test

**None of the four comparisons passed.** The mean loss for the original Palomar prediction is close to the expected value, but the estimated uncertainty is more than twice that value. An absence of dimming would also be consistent with these data.

| Model and band | Expected | Linear baseline | Quadratic baseline |
|---|---:|---:|---:|
| Original, Sleuth r | 1.81 | 1.88 ± 4.24 | 2.06 ± 4.30 |
| Radial SAP, Sleuth r | 1.37 | 2.79 ± 3.75 | 2.19 ± 3.88 |
| Radial PDC, Arizona R | 1.46 | −5.67 ± 6.45 | 12.27 ± 25.04 |
| Radial PDC, Arizona I | 1.46 | 0.05 ± 3.14 | 8.00 ± 12.43 |

Values are millimagnitudes of dimming. No measurement reaches even one estimated error from zero. The two Palomar comparisons improve slightly when the fixed transit model is added. The Arizona results change substantially with the local baseline. These nights provide no useful independent confirmation.

[All fit statistics](cmoldtest.csv) · [Original forecasts and decision rule](https://github.com/Krishiv-Thakuria/wonder/blob/a1001edc7c779db7c080ef96be364a2a1c653e33/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMHISTORY.md)
