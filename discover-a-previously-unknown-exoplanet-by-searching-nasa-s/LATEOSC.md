# A repeating wave can imitate a transit

**Correction to R197.** The TIC column of the two summary tables for 67584818 originally named 161402643. The writer used a fixed label. I reran both reductions using an explicit input ID check. All 24 entries now identify the right star and every other field was identical in the comparison. The figure, table above the methods, and conclusions are unchanged.

Two of the hot stars in the [small-star search](SMALLSTARS.md) show remarkably regular dips. In each case a much faster oscillation repeats almost exactly an integer number of times per proposed orbit. Both stars also have strong periodic *brightenings*. Their apparent transit strengths deserve a closer look.

![Two apparent transit signals compared to oscillations fitted away from their centers](lateosc.png)

The orange curves use only data outside the shaded windows. The proposed periods and windows were selected from all the recent data, so this is a diagnostic. It does not give an independent probability for a planet.

| Recent TESS observations | TIC 67584818 | TIC 161402643 |
|---|---:|---:|
| Number of fitted dips | 174 | 119 |
| Period in days | 0.334963 | 0.853410 |
| One out-of-window frequency, cycles/day | 17.91258 | 18.75033 |
| Cycles per apparent orbit | 6.00005 | 16.00172 |
| Original dip score | 11.08 | 8.38 |
| Score after removing sector-specific oscillations | 3.55 | 6.38 |
| Score after removing shared frequencies | 5.22 | 4.91 |
| Original mean corrected dip in ppm | 4,488 | 2,938 |
| Predicted by shared frequencies, ppm | 3,571 | 1,551 |
| Remaining mean dip, ppm | 917 | 1,388 |

The first star appears to have a dip every sixth wave. The second star's proposed orbit picks out every sixteenth wave of one oscillation. Folding at those periods keeps part of the oscillation in phase. Selecting the deepest repeat from many alternatives can also select an unusually large noise fluctuation. The rest of the dip is still unexplained. In particular, there is no basis for concluding that a planet causes the residual.

### What was withheld?

For each of the first three dips and first three brightenings on each star, exclude everything within 1.1 trial durations on either side of every predicted center. Retain the original two-minute sampling and impulse mask. Fit sinusoids to the remaining light between 3 and 135 cycles/day. Use the same frequencies for raw and corrected measurements with different coefficients for each. Do not select or change periods, widths or phases of the proposed transits during this check.

* In the first model, successively remove strong oscillations detected in each sector. The stopping score is normalized Lomb–Scargle power times half the number of points, with cutoff 27. Fit up to twelve modes.
* In the second, use the strongest separated peaks in a periodogram of all unmasked recent sectors, then refit amplitudes and phases per sector. The table and plot use cutoff 27. The files also show cutoffs 18 and 12. The leading brightening scores fall from 10.97 to 3.58 and from 8.33 to 1.59 at cutoff 27.
* Add a 1,000 ppm artificial transit at the same times after impulse filtering. It is zero on every sample available to the oscillation fit. Local depth estimates recover a mean increment of 994–997 ppm over the twelve test clocks. This tests depth preservation at the specified times only.

The figure uses mean corrected flux in four-minute bins with the standard error across points. The table uses local quadratic baselines, which can give larger depths than the center-to-average contrast in the figure. Scores are the original weighted combination of four standardized fits. They are not calibrated significance levels. The original peaks remain eligible for the separate test on earlier TESS visits. Those visits were not opened here.

### Reproduce

Start with [the first star's recent peaks](lateosc_input_67584818.csv) and [the second star's recent peaks](lateosc_input.csv). The commands download the recent public light curves listed in [the manifest](latestars.csv). The small-star search describes how those peaks are generated.

```sh
c++ -O3 -std=c++17 planeshape.cpp -o planeshape
python lateosc.py 67584818 && python latepoolosc.py 67584818
python lateosc.py && python latepoolosc.py
python lateoscplot.py
```

[Sector fits for TIC 67584818](lateosc_67584818.csv) · [Shared frequencies](latepoolosc_modes_67584818.csv) · [Resulting scores](latepoolosc_67584818.csv)

[Sector fits for TIC 161402643](lateosc.csv) · [Shared frequencies](latepoolosc_modes.csv) · [Resulting scores](latepoolosc.csv) · [Plotted points](lateosc_bins.csv)
