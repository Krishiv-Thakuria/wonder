# Which star could carry a 40-minute transit?

TIC 32556882 is [GALEX J053939.1−283329](https://simbad.idia.ac.za/simbad/sim-id?Ident=GALEX+J053939.1-283329), a hot subdwarf with a cooler G companion. Our search of the four recent TESS sectors found 12 positive dimmings at intervals of 8.674962 days, with a median fitted depth of 6,728 ppm in corrected light. The individual events are faint enough to require caution. This target was selected from many periods and stars. The first and second searches returned the same result because the new filter left these measurements unchanged.

## Light travel time

Suppose the dips are periodic in one star's frame. Its orbital motion toward and away from us changes the arrival times. A constant delay shifts the inferred reference time. A uniform change in delay shifts the inferred period. A straight line fitted to the recent observations already absorbs both effects. **An error of just a few seconds per fitted orbit can matter after 300 orbits.**

I integrated the measured line-of-sight motion of each star, subtracted the best linear trend through the delay at the twelve recent cycles and added the remaining curvature to the original prediction. This approximates the recent period estimator with an equal-weight linear fit. The main orbit uses [Molina et al. 2026, Table B.2](https://arxiv.org/pdf/2602.05008#page=16) with an 842-day period and eccentricity 0.033. The signs agree with the velocity peaks in [Vos et al. 2019, Fig. A8](https://arxiv.org/pdf/1811.00285#page=15). I also calculated offsets using their older circular 865-day solution.

| Earlier TESS sector | Cycle near middle | Hot star, minutes | G star, minutes | Older solution, hot star | Older solution, G star |
|---|---:|---:|---:|---:|---:|
| 5 | −313 | −70.2 | +48.2 | −12.6 | +9.3 |
| 32 | −228 | −54.3 | +37.2 | −14.7 | +10.8 |
| 33 | −225 | −52.4 | +35.9 | −13.2 | +9.8 |

Each recent hot-star offset stays below one minute in absolute value. The large earlier offsets include extrapolation of the period bias. They are not the light crossing time of the binary. The [timing table](delay325.csv) includes approximate 16th and 84th percentiles from varying the reported orbital parameters independently. These omit orbital covariances and transit period uncertainty. Sector zero denotes the recent events. Predictions include a margin around each older sector, so gaps and times outside coverage will reduce the event count.

## Frozen follow-up test

The general earlier-sector survey is already running. At this release the older data for this particular target have not yet been examined. This supplemental comparison uses three fixed predictions, the original linear clock and the two newer host corrections. The old orbit is for sensitivity only. No adjustment for a better fit on the earlier dates. Use the same 40.32-minute template, native two-minute cadence and local baseline fits. Require four windows over at least two sectors, four positive depths in both series, a combined score of four and a minimum raw and corrected quadratic score of 3.5.

Apply one common circular phase shift within each sector to all three predictions, independently between sectors. Use 524,288 trials and compare to the maximum across the three models. Require a tail probability at most 0.05 after multiplying by 193 stars and four dip predictions per star. This addresses those trials only. A favorable result would still need independent verification, as this is a secondary test within a broader search.

Run the first command offline. For the actual comparison use the second and third after saving the predictions. The three earlier filenames are in [the sample](latestars.csv).

    python delay325.py
    c++ -O3 -std=c++17 planeshape.cpp -o planeshape
    python delay325test.py --download

## Outcome on earlier data

**The original signal failed to repeat.** Each prediction had nine usable dates. For each, only four dates showed a positive depth in both measurements. Negative values below mean that the star brightened relative to the local baseline.

| Prediction | Mean corrected loss, ppm | Mean raw loss, ppm | Score | Simulated repeats that passed |
|---|---:|---:|---:|---:|
| Straight clock | 359 | 408 | 0.41 | 206/256 |
| Hot star, recent orbit | −1,155 | −990 | −0.72 | 216/256 |
| G star, recent orbit | −978 | −801 | −0.51 | 213/256 |
| Hot star, older orbit | 732 | 636 | 0.48 | — |
| G star, older orbit | 49 | −22 | 0.15 | — |

For the sensitivity calculation I injected the [measured median depths](lateaudit.csv) of 6,728 and 6,119 ppm into copies of the corrected and raw measurements with a 40.32-minute trapezoid. I varied the common orbital phase across 256 offsets per prediction, avoiding the original phase by at least three durations. Each injection uses the original cadence selection and the rejection threshold derived from the real data. The calculation refits depth and recomputes the noise scale. It tests sensitivity given the correct clock and template. In all three sets, even the weakest injected score exceeded that clock's real score.

These simulations share the same noise and offsets across models. They give no discovery probability. A weaker signal, a period error, changed dilution or an inaccurate model could still escape. The original search could also have picked an unusually deep set of noise fluctuations. This lead lacks support from the older dates.

[Products and hashes](delay325_files.csv) · [Windows](delay325_windows.csv) · [Tests](delay325_test.csv) · [Injected results](delay325_power.csv)

    python delay325power.py

The test and sensitivity commands use the cached data from the earlier download step.
