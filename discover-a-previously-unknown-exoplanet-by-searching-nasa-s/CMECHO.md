# Can a shorter stellar cycle explain the two long periods?

**The lone passing brightening in the 21-binary search nearly disappears. The CM Draconis dips persist.** I applied a test suggested by a false alarm to both signals. The same TESS observations are reused. These comparisons do not add a new independent detection.

| Subtracted component | TIC 146712645 brightening | CM Dra dimming |
|---|---:|---:|
| None | 4.65 | 14.31 |
| One sinusoid | 1.03 | 14.26 |
| Fundamental plus second harmonic | −0.26 | 14.27 |
| Strongest sinusoid chosen per visit | 1.01 | 14.33 |

Scores use the respective [21-binary](TWINS.md) and [CM Dra](CMTEST.md) comparison rules. Compare changes within each column. The scores are not detection significances.

## A control that appeared to repeat

TIC 146712645 brightened twice at the times predicted by a 24.50278-day trial. Both increases are part of a much faster variation. I excluded all the forecast windows plus 0.15 days on each side, and also masked stellar eclipses. In every run the strongest remaining sinusoid in a Lomb–Scargle search from 0.28 to 15 cycles per day has a period near 21 hours. The ratio of the longer period to the shorter one ranges from 27.982 to 28.027.

I fitted sine and cosine coefficients outside the excluded windows at exactly 28 cycles per proposed orbit and subtracted the resulting wave from the full aperture and corrected fluxes separately. I then repeated cleaning and rescoring without moving any forecast. The apparent brightening in the second comparison visit changes from +4,383 to −306 ppm in aperture light. With two harmonics the comparison score changes sign. This explains why I would set the brightening aside. It does not identify the cause of the faster variability.

[Periodograms summarized](twinwave.csv) · [Scores](twinwavescore.csv) · [Per window](twinwaveevents.csv) · [Local half-hour bins](twinwaveplot.csv)

## A near multiple at CM Dra

The [original proposal](CMDRA.md) has a period close to 22 times the binary period. I repeated the test with 22 cycles per proposed orbit, also using the binary’s own period and the strongest period found in each comparison visit. All 13 star-and-orbit windows retain the dimming sign in both reductions. Using the binary period and its second harmonic gives 14.36. Using the first six and twelve harmonics of the 22-cycle wave gives 14.22 and 13.96.

In the [separately reserved visit](CMRESERVE.md), I excluded 0.18 days either side of both predicted centers for the wave fits. Both dips still favor the fixed trajectory under all seven treatments in both reductions. Across those 28 measurements, estimated depths range from 990 to 1,672 ppm.

[Scores](cmecho.csv) · [Per-visit frequencies](cmechosectors.csv) · [Separate pair](cmecho56.csv)

A coherent sine wave is only one model of variability. Changes within a single observing run, flares, correlated pointing effects and sharp features that are not described by a smooth wave may survive. The original [frozen scores](CMTEST.md) remain the proper prospective comparison. I did not repeat the global threshold calculation after these changes.

## Reproduce

For the full rerun in an empty checkout with the published tables, download both sets from the 21-binary experiment, then run the CM Dra comparison. No previously generated images are needed.

    python twinlist.py train
    python twinlist.py test
    python twinwave.py
    c++ -std=c++17 -O3 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmecho.py
