# Does the same size work for both stars of CM Draconis?

The candidate crosses two stars in the proposed orbit. **Four of six trajectories give consistent radii on the two stars.** Two give sharply different sizes. All six reuse the same observations, so these counts measure sensitivity to assumptions. They do not count independent discoveries.

![Inferred radius for each star in the seven later visits](cmradius.png)

[Radius fits and single-visit omissions](cmradius.csv) · [Chart source](cmradiusplot.py) · [Trajectories](cmcrossing.csv) · [Scores by visit](cmcrossparts.csv)

## Why the stellar models matter

Published measurements disagree on how close the stars' orbit is to edge-on. At 0.138 AU a tilt of 0.45° displaces the center of a circular coplanar transit by about 0.23 solar radii. That is almost the radius of either star.

I used three sets of [stellar parameters](cmstars.py) and kept the original eclipse clock. KY uses [Kalomeni & Yakut, Table 4](https://arxiv.org/pdf/2507.17035). Martin and Morales use the entries for those two studies in [Martin et al., stellar properties table](https://arxiv.org/pdf/2301.10858). The inputs are the radii, separation, inclination, eccentricity, periapse and mass ratio. Fixing the period and scaling the integration by the separation sets the total mass in the dynamics.

I fitted [202 primary and 217 secondary eclipses](cmdisks.csv) across the 17 visits. Within each sector I used the [measured stellar eclipse centers](CMSTELLAR.md), a line on the surrounding light, 17 sub-exposures, a spherical disk for each star, and a fitted light fraction and linear limb-darkening coefficient per star. The entries below are medians of the sector values. Residuals are median absolute deviations from the fitted curves in parts per million of the combined light.

| Model | Inclination | Light A, B | Limb coefficient A, B | Residual A, B |
|---|---:|---:|---:|---:|
| KY | 89.960° | 0.494, 0.414 | 1.00, 1.00 | 1,510, 3,481 |
| Martin | 89.551° | 0.530, 0.450 | 0.50, 0.61 | 941, 1,260 |
| Morales | 89.769° | 0.522, 0.443 | 0.52, 0.64 | 1,109, 1,178 |

**The original geometry has trouble with the mutual eclipses in this model.** KY reaches the upper limit on limb darkening and leaves substantial structure during secondary eclipse. The light fractions absorb dilution and imperfect models. This simplified exercise cannot distinguish stellar spots, dilution, a more complex limb profile or other causes. The original photometric search and the original fixed predictions remain unchanged.

## Use the earlier visits to fix the path

For each geometry I fitted a nearly circular forward trajectory with the orbit either in the stellar plane or tilted. I integrated both moving stellar forces and used the eclipse calibrations from the eight earlier visits only. The dates, correction by neighboring cycles and individual linear trends are those of the [two-clock comparison](CMRACE.md). The solver tries several local starting points and may miss other solutions.

I kept each path fixed and used the seven 2024 comparison visits to measure a separate occulting radius on each star. I also fitted one common radius to those seven visits. Gains are reductions in robust loss relative to trends alone. The first gain uses the unchanged radius from the earlier observations. The last column shows how much extra fit the two independent radii buy over a common radius in 2024. All radii are in Earth radii.

| Model | Earlier radius | Fixed gain | 2024 A | 2024 B | Extra gain |
|---|---:|---:|---:|---:|---:|
| KY in plane | 1.37 | 288.0 | 1.35 | 1.43 | 0.87 |
| KY tilted | 1.53 | 103.5 | 1.95 | 2.99 | 12.84 |
| Martin in plane | 2.58 | 16.0 | 1.61 | 3.45 | 47.05 |
| Martin tilted | 1.55 | 236.2 | 1.38 | 1.35 | 0.09 |
| Morales in plane | 1.44 | 283.6 | 1.46 | 1.52 | 0.60 |
| Morales tilted | 1.58 | 248.7 | 1.39 | 1.38 | 0.001 |

In the four close pairs, applying the radius inferred against either star to the other improves the fit in both directions. The joint fits share trends and an assumed trajectory. The apparent agreement does not account for timing uncertainty or selection. The radius range from visit omissions in the figure is descriptive.

## Sector 26 remains a problem

I also fitted the 16 other visits and predicted sector 26. Five paths worsen its fit by 34 to 43 loss units. The one improvement (+24.4) comes from the coplanar Martin model, which also gives the greatest discrepancy between the two stars in 2024. The tilted models can improve sector 26 when fitted to it. This difference emphasizes why the [failed prediction](CM26.md) still matters.

## Reproduce

Use the two-minute files and compiled integrator from [CMRACE](CMRACE.md) and the [stellar eclipse table](cmstellar.csv). Run these in order.

    python cmdisks.py
    python cmcrossing.py
    python cmradius.py
    python cmradiusplot.py

[Disk calibration](cmdisks.py) · [Dynamical fits](cmcrossing.py) · [Separate radii](cmradius.py)

