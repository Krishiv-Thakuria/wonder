# A testable physical hypothesis for CM Draconis

If the dips are transits, one plausible explanation is an object with a radius of about **1.55 Earth radii** orbiting both stars every **27.93 days**. I fitted a small body moving in the gravitational field of both stars, using 26 short windows chosen in the earlier [timing analysis](CMGEOMETRY.md). The forward trajectory fits these windows better than the reverse one. Neither the direction nor planetary origin is established.

![Raw TESS light curves aligned with a common trajectory](cmstack.png)

Each panel uses the system's total light. The labels indicate which star the model predicts is crossed. The [plotted points](cmstack.csv) use the original local slopes from [the raw photometry](CMWINDOW.md). The trajectory sets times and widths for all 13 pairs without fitting an independent timing offset for any visit. A half-width is the time from the midpoint to half the peak attenuation. Dots summarize the median of individual visit means within each bin.

## What fits and what still needs testing

The same forward trajectory improves the robust fit relative to a local straight line in all 26 raw aperture windows. The equivalent fit to the corrected light also improves all 26. These are selected windows from the same observations. The gains are descriptive. The earlier [reserved-sector experiment](CMTEST.md) is the separate test.

| Fit | Mean conjunction interval | Radius in Earth radii | Improvement over local lines |
|---|---:|---:|---:|
| Raw, forward | 27.93339 days | 1.55 | 542.6 |
| Raw, reverse | 27.93382 days | 1.46 | 445.2 |
| Corrected, forward | 27.93348 days | 1.58 | 533.7 |
| Corrected, reverse | 27.93390 days | 1.49 | 446.8 |

The forward fits bring the radius close to 1.55 Earth radii even if a visit is left out. Across all single-visit omissions the raw radius spans 1.53–1.56 and the corrected radius spans 1.56–1.59. **An important failure** occurs when the very early sector 16 is omitted. The fit extrapolates poorly back to those dips in both reductions. The other 12 omissions improve on a local line in each omitted visit. This checks sensitivity after selection, starting from the full solution. The ranges are not confidence intervals.

Longer visits were deliberately left out of this fit. In particular the forward trajectory predicts a roughly six-hour event near BTJD 2011.20 in sector 26. A different window in the original analysis showed a net brightening there. A bright spike and the eclipse gap complicate this comparison. It needs a separate test. The [new crossing table](cmforecast.csv) includes those earlier dates, which have been inspected, and sector 56, which has not.

## Physical assumptions

I treated the stars as moving point masses on a fixed eccentric orbit with [published parameters](https://arxiv.org/abs/2507.17035) and the third body as massless. The model has six initial coordinates and one radius, integrated with RK4 in both directions from BTJD 2877.36. The code uses the exact reference time in [cmdynamics.py](cmdynamics.py). The tables give positions in binary separations and velocities in separations per day in the frame of the binary plane. The optimization variables k and h are local shape parameters. They are not the osculating eccentricity components.

I initialized the fits from [individual transit times](cmdynamics.csv), computed light losses for two limb-darkened disks, then optimized one trajectory against all the short exposures. I assumed stellar light fractions 0.545 and 0.455, linear limb darkening 0.45 and negligible extra dilution. Local baselines vary independently. A soft loss downweights high residuals. The model neglects light travel time, spot occultations, additional bodies and feedback on the binary. The fits sample several starting points and can miss other solutions. The reported gain is twice the change in robust loss, without a correction for correlated samples.

An independent SciPy DOP853 integration of the same four states differs by less than 122 km over the sampled dates. Reducing the RK4 step from 0.075 to 0.025 days gives differences under 4 km. Raising exposure subsamples from three to nine changes the reported gains by less than 0.1.

The mean distance is about 0.138 AU. Using stellar luminosities of 0.006 and 0.005 times the Sun's and averaging the two inverse-square fluxes gives 0.58 times Earth's irradiation. Balancing absorbed power and thermal emission over a uniform sphere gives about **243 K** for zero Bond albedo or **223 K** for 0.3. These are equilibrium estimates with no atmospheric model. The measurements give no surface temperature or evidence of habitability.

[Starting points and fits](cmshape_all.csv) · [Selected initial states](cmshape.csv) · [Each window](cmshape_parts.csv) · [Omissions](cmomit.csv) · [Predictions after omissions](cmomit_pred.csv) · [Numerical and physical checks](cmvalidate.csv)

## Separate prediction for sector 56

The [raw forward model](cmshape.csv) predicts peaks at **BTJD 2849.2550 and 2849.6147**, separated by about 8 hours 38 minutes. The estimated maxima are 1,698 and 1,764 ppm. This is the primary forecast. Do not tune timing, direction, depth or width after seeing this sector. Its images overlap a separate fast-cadence study. Freeze that study's bright-group forecasts before retrieving sector 56.

[The comparison code](cmreserve.py) applies the same exposure-integrated signal to raw and corrected flux and compares with a local line fit in each window. It repeats at integer multiples of the binary period in the sector. Require at least 14 in-transit points and 28 preliminary reference points per crossing with at least 20 retained. Require a positive measured depth and an improvement in both reductions of each crossing. The sum of the two gains using the weaker channel total must rank first among at least eight complete pairs including the prediction. If coverage is inadequate report that. The code was exercised on sector 85. Even a pass in one visit cannot establish planetary origin.

## Reproduce

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmdynamics.py
    python cmshape.py
    python cmvalidate.py
    python cmomit.py
    python cmstack.py

The saved fits allow the checks and chart to be run separately after compilation. All light curves are based on observations by NASA TESS at MAST. A future comparison will use the command below.

    python cmreserve.py
