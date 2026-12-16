# Could an eclipse 13.7 arcseconds away mimic TOI-1438?

With the [brighter, revised estimate](REDLIGHT.md) of how much red light the nearby star contributes, a simple eclipse there still predicts **more dimming than we see** in the Palomar images. The comparison assumes the same fractional eclipse depth in TESS and in the ZTF red bands. That assumption can break for two stars of different colors.

![Observed losses compared to the eclipse hypothesis](shadow1438.png)

## What the shape can tell us

Use the [fixed 2.46178629 day clock](physical1438.csv) and fold both sets of measurements from the same 38 TESS sectors into half-minute bins by absolute time from predicted center. Fit 30,996 symmetric profiles, accounting for two-minute integration. I varied first-to-last contact time, ratio of radii, impact parameter, limb darkening and dilution. Depth scales freely up to the maximum a dark disk can block on that neighbor, assuming equal aperture fractions. The small-planet reference uses a 1% radius ratio template with free amplitude.

* The corrected data improve the weighted squared residual sum by 114.1 for the planet template. For a disk no larger than the eclipsed neighbor the best improvement is 103.7 under the MIT calibration. The raw comparison is 104.7 vs 96.7.
* A much larger disk can hide the entire smaller star. The shapes become almost indistinguishable. At a radius ratio of ten, the edge of this grid, the corrected improvement reaches 113.6. Treat this as a geometrical limit. I did not require a self-consistent binary mass, luminosity, density or color. The grid scores are descriptive, with no correction for search or correlated noise.

## How much of that eclipse should Palomar have seen?

Use the same [20 r and i exposure pairs](TOI1438.md) selected before this model. They lie 1–28 minutes from the fitted center. Evaluate each TESS fit at each time. Combine the two filters using the measured control flux in each band and inverse variance pair weights. Independently resample the TESS sectors and the 19 test dates with controls 1,024 times, refitting the shapes at fixed timing. Intervals condition on these choices.

* The nominal Palomar loss of 2.2% has a central resampled range of −10.2% to 14.9%. With the most generous of the three plotted light budgets, the expected loss is 27.3% (22.6–33.9%). The central range of the paired difference starts 11.7 percentage points above zero. Repeating this with raw TESS data and a linear sky estimate reduces that lower endpoint to 5.8 points.
* For the nominal estimate, the upper 97.5th percentile of the measured-to-predicted loss ratio is 0.53. A smaller red-band depth, strongly unequal aperture fractions, a wrong clock, or biased faint-star flux recovery could matter. Unresolved stars and residual errors in the TESS detection itself remain open. This constrains one possible false positive. It does not identify a planet.

[Fold by sector](shadowfold.csv) · [Shape grid maxima](shadowgrid.csv) · [Results and sensitivity](shadow1438.csv) · [Palomar data](ground1438.csv)

    python shadow1438.py
    python shadowshow.py

To regenerate the folded input, follow [the original photometry instructions](TOI1438.md) through transit1438.py and use shadow1438.py --fold. The common overlap integrator now treats a fully hidden smaller disk explicitly by clipping the lower radius of the partial annulus to the upper one. The original TOI-6257 single-event models used ratios below unity and the two-star calculation already handled complete coverage separately. The new script tests complete coverage and monotonicity through radius ratio ten.
