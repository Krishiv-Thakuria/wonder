# Two predictions hit every observed dip. What happened in between?

**Both predictions skip many other dips.** In two early high-scoring fields from the [TESS-to-K2 test](BACKLOCK.md), a shorter cycle explains all of the trial dates as well as 72 additional minima. We discard the proposed longer periods as evidence for extra planets. This follow-up uses the refined TESS timing and zero-flag K2 measurements. It does not change the test list or thresholds.

![Local contrast on the forecast dates and interleaved minima, beside the complete phase curves](backcycles.png)

The left panels use the original transit masks and show loss relative to the adjacent windows in parts per thousand. The right panels use all phases of the shorter variation, including the primary eclipses near the boundaries of the upper panel. Lines show median corrected brightness and shading shows the 16th to 84th percentiles in 80 equal phase intervals. The dashed line is the phase of the trial prediction.

## EPIC 210935498

The seventh-ranked 1.577242-day TESS forecast has 45 nominal cycles inside K2 coverage. Without catalog masks, 44 have sufficient good measurements. With the original masks, **only 15 remain, exactly every third cycle**. All 15 dim in both products, giving a score of 9.24. Their separations are about 4.732 days. Each falls between phases 0.494 and 0.500 of the catalog 1.1829266-day period relative to BTJD 61.84539. The [K2 eclipsing binary catalog](https://keplerebs.villanova.edu/k2?page=5) lists this system near 1.183 days. The earlier [TESS trigger comparison](backoverlap.csv) also found overlap at all 14 scored TESS events.

Take three quarters of the proposed period, 1.182932 days, and use the first selected event to set phase. The original dates now mark every fourth such minimum. All **42 additional usable windows** dim in both reductions. Median corrected contrast is 1,727 ppm on those dates and 1,654 ppm on selected dates. The sequence fits repeated secondary minima.

## EPIC 210463428, TOI-2455

The third-ranked 3.932445-day prediction has 17 of 17 events dim in both products, scoring 7.53. Its period divided by three is 1.310815 days, close to half of the [2.624-day photometric variation](WAVE428.md) seen in TESS. At this shorter interval **30 additional usable windows** all dim in both reductions. Their median corrected contrast is 5,183 ppm compared with 5,696 ppm on the selected dates. The broad modulation spans the entire cycle. The data do not require an extra transiting object at 3.932445 days.

The shorter periods were chosen after seeing the held photometry. Additional minima are a diagnostic of aliasing. They are correlated and should never be counted as independent confirmations.

## Reproduce

[Timings](backcyclepred.csv) · [All windows, including excluded ones](backcycles.csv) · [Phase curves](backcyclefold.csv)

    python backcycleplot.py

To retrieve the two public EVEREST campaign 4 products and regenerate the measurements, run the following.

    python backcycles.py
    python backcycleplot.py
