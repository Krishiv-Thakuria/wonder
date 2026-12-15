# Recovering the second eclipse years later

A binary star can contribute a shallow dip between deep eclipses. Even a tiny discrepancy between two fitted periods accumulates over thousands of days. On EPIC 210958990, the [catalog](backbinary.csv) gives periods differing by 18.5 seconds. At the TESS dates, that discrepancy puts the smaller eclipse several hours away from its listed prediction.

![TESS brightness measurements at the two eclipse times](binaryshape.png)

## Where the additional dips come from

I matched the [256 K2 targets](backhosts.csv) against all 1,060 entries in [Kruse et al. table 9](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/244/11/table9), which covers campaigns zero through eight. Five identifiers match two entries each. The [paper](https://arxiv.org/pdf/1907.10806#page=22) specifically identifies both a 7.65-day candidate and a 5.27-day binary on EPIC 220598367, with two possible sources. Both components of a blended field can affect the light curve.

I labeled the deeper catalog eclipse the primary. In TESS, the [original periods and epochs](binarydepth.csv) place the secondary on a dip in both raw and corrected flux in 36 of 81 usable windows. Applying the primary period to both epochs gives 56 of 81. Refining the period on the primary alone gives 76 of 80. This comparison uses the same stars. The windows can change with the prediction.

| EPIC | Refined days | Period adjustment (s) | Secondary dim in both | Corrected depth (ppm) | Raw depth (ppm) |
|---|---:|---:|---:|---:|---:|
| 201407812 | 5.653610 | −0.99 | 11/11 | 90,401 ± 249 | 90,293 ± 229 |
| 201683540 | 3.922356 | +6.31 | 15/16 | 6,392 ± 743 | 5,892 ± 717 |
| 210958990 | 1.702349 | +0.50 | 35/37 | 1,043 ± 164 | 939 ± 148 |
| 220258394 | 15.960526 | +2.48 | 4/5 | 1,932 ± 814 | 1,217 ± 472 |
| 220598367 | 5.272475 | −12.51 | 11/11 | 4,791 ± 778 | 2,824 ± 437 |

The uncertainties are standard errors across events. The two reductions share exposures. Event counts are descriptive, with no assumption that the individual measurements are statistically independent.

## Which apparent planets does this affect?

Of the [80 search peaks on these five fields](backbinaryhits.csv), 12 dips and zero brightenings get at least half of their summed score from three or more fitted eclipse overlaps in at least two sectors. For an overlap, centers must be closer than half the sum of durations. Two leading dips are affected.

* **EPIC 210958990** has a 0.85314-day trial. All 37 scored events line up with eclipses using the shared period. Zero do if both periods are extrapolated separately, even adding one nominal uncertainty in quadrature from the epoch and period to the overlap tolerance. Simply using the catalog primary period for both already catches all 37.
* **EPIC 220598367** has a 5.26846-day trial. Six of ten windows overlap and contribute 68.7% of the sum. The four remaining windows score 3.93 on their own. The binary interpretation was already in the literature.

This is a retrospective check of [TESS training data](FLAGGED.md). It uses published K2 ephemerides, with no access to the reserved K2 light curves. It does not edit the forecasts or their acceptance rules.

## Measurement

Keep catalog epochs fixed and convert table times to BJD minus 2457000. Subtract a line through the flanks between 0.77 and 1.65 eclipse durations on either side. Measure the mean loss of light within 0.42 durations of center. Require at least 45% of a full duration in two-minute samples in each interval, with a minimum of eight.

Try 281 period values spanning up to 3.5 durations of drift at the end of the TESS data. Limit this excursion to avoid the other eclipse. Require at least three primary events and 80% of the most complete trial's coverage. Maximize the median across primary events of the weaker of the two depths. Apply the resulting period to the published secondary epoch. Verify the final primary and secondary measurement windows do not intersect. The [fits](binaryfits.csv), [event measurements](binarytimes.csv) and [local profiles](binaryshape.csv) are included. The grid estimates are diagnostic and have no formal precision implied by the displayed digits.

## Reproduce

Run the saved-data checks first.

    python binarydepth.py --offline
    python binaryfield.py --offline
    python binaryplot.py

From a fresh checkout, download the catalog and the TESS files on the five fields, then rebuild their training peaks.

    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python backbinary.py --fetch --catalog
    python binarydepth.py --fetch
    python binaryfield.py
    python backbinary.py --partial --rescan
    python binaryplot.py
