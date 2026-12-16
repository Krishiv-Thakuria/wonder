# Does the CM Draconis signal survive at 20-second cadence?

The [original forward trajectory](CMORBIT.md) improves on a local line in **25 of 26 windows** in both the aperture and the corrected fast light curves. It uses the previously published times, radii and widths. The exception is the crossing of star 1 in sector 52. A free depth there gives only 38% of the predicted strength in aperture flux. Across all windows the median fitted multiplier is 0.92 in aperture and 0.93 in corrected flux. Individual events vary substantially.

The two [sector 56 predictions](CMRESERVE.md) give mean drops of 1,313 and 1,205 parts per million in the fast aperture light, in time order. I measured the mean from exposure centers for which the predicted loss exceeds 800 ppm. The [full results](cmfast.csv) include file names, hashes, local depths and fit gains. The [binned flux](cmfast_points.csv) uses two-minute bins centered relative to the individual prediction, with point counts recorded.

### What the comparison tests

The telescope accumulates both products from overlapping exposures. [NASA’s description of cosmic ray mitigation](https://heasarc.gsfc.nasa.gov/docs/tess/TESS-CosmicRayPrimer.html) explains the different handling of 120-second and 20-second targets. This checks sensitivity to sampling and processing. It adds no independent visit and no new significance estimate. The early sector 26 problem predates the fast data used here.

For each peak I used up to 130 minutes on either side, excluding stellar eclipses. The score refits a line with a robust loss for each hypothesis. The reported descriptive depth uses a separate baseline fitted to sidebands. My initial requirement for at least 20 sideband points on each side failed at three windows because of coverage near eclipses. I report all 26 and flag the issue here. For star 2 in sectors 52, 85 and 86 the depth depends heavily on a one-sided trend. Requiring both sides leaves 22 favorable comparisons in 23 windows.

### Verify

    python cmfastcheck.py

For a direct rerun from MAST via the public TESS bucket, download the thirteen fast files through the script.

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmfast.py
    python cmfastcheck.py
