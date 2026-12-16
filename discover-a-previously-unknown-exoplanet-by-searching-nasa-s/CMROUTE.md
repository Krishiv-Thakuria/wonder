# Does the light deficit follow CM Draconis across the sky?

**A fixed background star looks less likely.** CM Draconis moves about 1.62 arcseconds a year. From 2019 to 2024 it moved almost eight arcseconds, a substantial fraction of one TESS pixel. The position of the missing light during the proposed transits shifts in roughly the same direction. Across three choices of timing model its estimated motion along the binary’s track ranges from 1.89 to 2.21 arcseconds a year. Stellar activity or an instrumental effect at CM Dra itself would follow it too.

![Position estimated in three observing seasons and motion from the individual visits](cmroute.png)

## Results

The yearly motions below are in arcseconds. Positive values in the first column of estimates point along the binary’s known motion. The second axis is perpendicular to it. For comparison CM Dra itself should give +1.62 and zero. The evidence is imperfect. In the coplanar case the perpendicular component differs from zero by almost two estimated errors.

| Timing model | Visits | Along | Across | Along when omitting one visit |
|---|---:|---:|---:|---:|
| [Coplanar](CMQUIET.md) | 16 | +2.21 ± 0.59 | −0.97 ± 0.52 | 2.11 to 2.38 |
| [Tilted](CMQUIET.md) | 17 | +1.89 ± 0.58 | −0.63 ± 0.50 | 1.70 to 2.19 |
| [Original](CMORBIT.md) | 16 | +2.07 ± 0.58 | −0.53 ± 0.49 | 1.93 to 2.29 |

The three estimates share measurements. The coplanar and original versions lack enough points around the predicted dip in sector 24. All include the [problematic sector 26](CMLONG.md) and [sector 56](CMRESERVE.md). The fit uses individual visits. The left panel averages them into three groups for display.

## Method

Use the stars' mutual eclipses to identify the binary in each [TESS pixel file](cmfollowfiles.csv). Around each predicted dip fit a local line, changes in pointing and the predicted light-loss shape simultaneously. Downweight large residuals in the circular aperture. Use the same weights in every pixel. Measure signed first moments of the resulting light deficit relative to the eclipse image. Correct for the finite aperture by shifting that image by four arcseconds each way along both axes. This assumes a locally linear response.

Fit the moments directly to a sky offset and drift multiplied by the measured light loss. This avoids dividing each noisy image by a small measured depth. Rotate the axes to align the first with the proper motion from [the Gaia field](cmfield4.csv), then add the binary motion back to measure absolute displacement. Use the larger of propagated pixel error and empirical scatter from placements on other binary cycles. If identical nominal depths are substituted for the observed losses, the three along-track results are 2.29, 1.92 and 2.11.

## Stationary-source check

I generated 32,768 synthetic sets per model with unknown constant position fitted separately for a stationary or moving source. I perturbed both the light deficits and positions with the same draw from other binary cycles within each visit. In the stationary trials with observed amplitudes, the estimated motion reached the measurements in 202, 556 and 366 trials respectively, in table order. With a source moving like CM Dra all three observations fall within the middle 95% of their simulated distributions.

These fractions are descriptive. They depend on the chosen models, residuals sampled from a small number of days and a local approximation to the pixel response. The same data selected and helped fit the predictions. Persistent pointing errors, nearby co-moving sources, motion in the stellar images and differences in detector response between visits can affect the result. The test cannot identify the cause of the dimming.

[Pixel moments and other placements](cmfollow.csv) · [Visit estimates](cmonepath_visits.csv) · [Motion estimates](cmonepath.csv) · [Stationary checks](cmstationary.csv) · [Seasonal points](cmroute.csv)

## Reproduce

    python cmonepath.py
    python cmstationary.py
    python cmrouteplot.py

To regenerate the moments first, use a new directory with the code and published tables. The pixel files total about 740 MB.

    c++ -std=c++17 -O3 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmfollow.py

Based on NASA TESS pixels obtained from MAST.
