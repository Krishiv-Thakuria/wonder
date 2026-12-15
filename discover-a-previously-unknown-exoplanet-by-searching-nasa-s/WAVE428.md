# The 2.624-day TESS peak on TOI-2455

**Stellar variability can explain much of this dip.** EPIC 210463428, also TIC 434260570, has a separate 4.72049-day catalog signal. I excluded the catalog windows, as in the [TESS search](FLAGGED.md). This check concerns a proposed additional orbit.

![Six sectors of TOI-2455 with the trial interval shaded](wave428.png)

[Frensch et al., Appendix B.2](https://arxiv.org/pdf/2510.11703#page=15) identify TOI-2455 as a rapid rotator from spectroscopy. This motivates checking for broad periodic changes in brightness. The rotation period and the source of each brightness change are not independently established here.

## What else happens at those times?

The [leading dip](waveclocks.csv) has a period of 2.6240126 days and a trial duration of 1.5 hours. Among [52 windows](wave428.csv), 46 are dim in both products. But 41 of [50 usable windows halfway between predicted transits](waveopp.csv) are also dim. For 37 pairs with a measurement at the predicted time and one half a cycle later in the same sector, the average difference in depth is 195 ± 398 ppm in corrected light and 419 ± 404 ppm in raw light. These are descriptive standard errors across pairs, with no correction for correlated changes or the selection of the period.

I searched the [brightness of each sector separately](wavespec.csv) using a Lomb–Scargle periodogram between 0.15 and 15 cycles per day. In sectors 32, 43, 44, 70 and 71, the strongest period is between 1.307 and 1.313 days. In sector 98 it is 0.655 days. All six results persist when I remove measurements within 2.7 hours of each trial center.

## Predicting the missing parts

Fit a line plus sines and cosines with a fundamental period equal to half the proposed orbit. Fit each sector and flux product separately using only observations outside those removed intervals. The code checks that no measurements in the original 52 centers or their reference intervals enter the fit. The trial period itself was selected using the entire training series. This is a sensitivity test on those data.

| Terms used | Corrected mean loss (ppm) | Raw mean loss (ppm) | Dim in both |
|---|---:|---:|---:|
| Original | 2,226 ± 277 | 2,321 ± 267 | 46/52 |
| Fundamental | 1,885 ± 285 | 1,969 ± 276 | 40/52 |
| Through second harmonic | 1,050 ± 288 | 1,157 ± 279 | 31/52 |
| Through fourth harmonic | 733 ± 279 | 888 ± 271 | 28/52 |
| Through sixth harmonic | 544 ± 291 | 831 ± 281 | 26/52 |

The [plotted model](waveprofile.csv) uses up to the sixth harmonic. All periods in that model are at least 5.24 hours. Substantial sector dependence remains, with corrected mean residuals from −1,070 ppm in sector 71 to 1,982 ppm in sector 98. A possible smaller transit cannot be ruled out by these tests, but the original score gives little support for one. No K2 test data enter this analysis.

## Reproduce

    python wave428.py --offline
    python waveplot.py

Rebuild from TESS files in a fresh checkout.

    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python wave428.py --fetch
    python waveplot.py
