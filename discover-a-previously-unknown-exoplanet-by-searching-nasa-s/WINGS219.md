# What made the biggest apparent dip on K2-219?

The [first TESS trial](clock219.csv) on EPIC 220592745 repeats every 4.93544 days, between [two reported periods](https://exoplanetarchive.ipac.caltech.edu/overview/K2-219%20b). It scores 7.21 with positive combined contributions in [ten windows](events219.csv). The largest apparent single loss is 5,119 ppm in corrected light and 5,042 ppm in raw light, at BJD 2459480.48958.

![TESS sector 43 measurements on K2-219](wings219.png)

A [simulated brightening](CHAINS.md#when-a-brightening-becomes-an-apparent-dip) illustrated a problem with local brightness estimates. Here the measured loss depends strongly on whether a bright excursion enters the baseline. A line through the measurements 1.9 to 3.4 durations from center puts corrected flux **1,599 ppm above** that line during the predicted transit and **12,426 ppm above** it in the following comparison interval. The corresponding raw values are 1,655 and 12,365 ppm. Both products use the same exposures. The brightening's origin remains uncertain.

The original reference intervals span 0.70 to 1.64 durations on either side. The separate check in chainwings.py measures from 0.70 to 1.70 and requires additional coverage farther out. The trial duration is 2.25 hours. Times in the [two-minute measurements](points219.csv) use BJD minus 2457000, with offsets in trial durations. The plot shows the points retained by the original cleaning and masks.

## What remains

[Seven windows](wings219.csv) have adequate coverage farther out. The average loss at their centers is 298 ± 337 ppm in corrected light and 189 ± 321 ppm in raw light. Dropping the bright excursion leaves six with means of 614 ± 138 and 496 ± 110 ppm. The errors are standard errors among events. The original score on the other nine windows is 6.10.

The six are a subset chosen after inspecting the data. The trial period was itself selected on these sectors. This weakens one event without deciding whether something else repeats at the predicted times. The [K2 test](FLAGGED.md) retains the original forecasts.

## Reproduce

    python wings219.py --offline

To repeat the full TESS search on this field, including the measured windows, use a fresh checkout.

    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python wings219.py --fetch
