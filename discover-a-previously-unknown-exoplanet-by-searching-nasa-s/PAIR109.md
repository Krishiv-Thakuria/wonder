# Two similar periods, two different stars

![Training signals compared at two stars](pair109.png)

The first dip predictions for TOI-1224 and TOI-1438 differ by only 17.7 seconds per orbit. Their host stars lie in opposite celestial hemispheres. The similar period caught our attention in the training data. All measurements here reuse those data, so this comparison cannot establish the significance or independence of either dip. TOI-1224 is in the new 60-star search. TOI-1438 served as a retrospective [development check](SPLIT109.md).

## What changes when the baseline can bend?

Use the [original training predictions](predictions109.csv) on TOI-1224 and the [control predictions](training_control109.csv) on TOI-1438. Use both leading periods and epochs without adjustment, keeping a central window of 1.44 hours in both cases. Remove known transits. Measure a straight or cubic baseline on the same exposures 1.08 to 4.32 hours either side of the predicted midpoint. Require at least 50 usable exposures on each side plus the original search coverage cuts. Residuals use the exact predicted time, so the window counts differ from the rounded time grid used in the search.

| Training statistic | TOI-1224 | TOI-1438 |
|---|---:|---:|
| Trial period in days | 2.461593 | 2.461797 |
| Median sector power at half that period | 0.6960 | 0.00047 |
| Sector count | 7 | 25 |
| Usable dips | 48 | 182 |
| Straight line depth, ppm | 2,138 ± 149 | 111 ± 18 |
| Cubic depth, ppm | 702 ± 143 | 117 ± 20 |
| Cubic depth from raw aperture flux, ppm | 717 ± 144 | 114 ± 19 |
| Cubic depth halfway between dips, ppm | 142 ± 114 | 24 ± 22 |

The power uses a single sine and cosine with a constant offset in each sector, with standard Lomb–Scargle normalization. TOI-1224 varies strongly on a 1.23-day cycle in every training sector, consistent with stellar rotation. Its apparent depth is very sensitive to the baseline. The smaller TOI-1438 dip is stable under this particular choice. The uncertainties in this table are standard errors across selected windows. Selection, time correlations and timing uncertainty can all make them overoptimistic.

## Use the star itself half an orbit away

For each possible dip, interpolate all three segments a half orbit before, on, and a half orbit after the event to a two-minute relative grid. Exclude points without adjacent exposures. Use only times represented in all three segments. Subtract the average of the flanking light curves, fitting a line 1.08 to 3.84 hours from center. This cancels a stable signal at exactly half the period, including any genuine planet at half the period. It increases random noise and reduces the coverage.

| Mean over sectors in matched triplets, ppm | TOI-1224 | TOI-1438 |
|---|---:|---:|
| Usable triplets | 31 | 104 |
| Half an orbit earlier | 1,569 ± 278 | 5 ± 23 |
| At predicted time | 1,931 ± 253 | 71 ± 22 |
| Half an orbit later | 1,505 ± 304 | 47 ± 23 |
| Central excess over the mean of both flanks | 395 ± 103 | 45 ± 32 |
| Sectors with positive excess | 7 of 7 | 14 of 25 |
| Rank in 100 phase offsets, corrected flux | 7 | 11 |
| Rank in 100 phase offsets, raw flux | 8 | 7 |

The error bars in this table use the variation among sector means, including the covariance of the three segments in the difference. For TOI-1438, much of the reduction in depth already occurs when limiting the measurement to triplets. The offsets include the prediction, sample the full orbit in steps of 0.01 cycles and overlap one another. These ranks are a diagnostic, without any correction for the initial search. Neither star has a unique central excess in this comparison. TOI-1224 still has a residual to test but the large repeating modulation makes it a poor basis for a planet claim. Both previous sets of predictions remain unchanged.

[Power by sector](similarstars.csv) · [Events](similarwindows.csv) · [Samples for the plot](similarsample.csv) · [Triplets](half109.csv) · [Phase shifts](parity109.csv)

Run from the challenge folder. The first three commands require only the published tables and dependencies. The last two remeasure the stars from the public two-minute light curves. No reserved sectors from the 60-star experiment are used.

    python similar.py --offline
    python parity109.py --offline
    python plotpair109.py
    python similar.py
    python parity109.py
