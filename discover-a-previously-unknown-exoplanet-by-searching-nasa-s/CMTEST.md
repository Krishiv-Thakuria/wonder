# The 27.9332-day prediction repeats on CM Draconis

**[Direction correction](CMORIENTATION.md)** The initial six-minute search used the opposite sign convention to the two-minute tests. The direction labels below refer to the two-minute tests unless stated otherwise. All 216 tests reproduce, including the four passes.

**A signal worth investigating.** The first reverse-motion prediction from the [original study](CMDRA.md) passes the test on reserved TESS observations. This identifies a repeatable pattern in the light of the system. Its source, orbital interpretation and novelty are still open.

![Comparison at two original predictions](cmtrace.png)

## What was fixed

I [published all 72 paths and the decision rule](https://github.com/Krishiv-Thakuria/wonder/blob/a7682bbbb15bf20c37cb55d64a224c55e0a1c5dc/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMDRA.md) before retrieving these nine comparison sectors. For each path the test allowed three periods. The best one used **zero offset** from the original reverse prediction, P = 27.9332034247 days and barycentric conjunction at BTJD 2318.69291018. These digits specify the grid point, not the precision of a measured orbit.

## What happened on new dates

* The nine sectors contain 120,151 quality-screened timestamps. Seven have coverage at predicted events. All seven show net dimming in each flux reduction. Sectors 77 and 80 contribute no measurements to that particular test.
* Each of the **13 covered star-and-orbit combinations** shows mean dimming in both reductions, 283 two-minute samples in total. Median window depths are 1,162 ppm in corrected and 1,164 ppm in raw aperture residuals. The two reductions share photons. The test does not resolve the two stars. The assignment to a star is a model prediction.
* The score is 14.31, with a minimum 12.91 after omitting one sector. None of the 32,768 rotated trial maxima over all 216 combinations reaches that score. The largest is 11.05. The plus-one tail estimate is 0.0000305 under this specific rotation model. It is limited by the number of trials. It is neither a probability of planetary origin nor a correction for all explorations in this project.
* Four combinations pass. They describe **one family**. All three variants of the reverse path pass. For the forward path the central value scores −0.37, but its positive offset reaches 6.84. Neither the stationary control nor any brightening passes. A rotation check can miss binary activity, regular instrument patterns, cadence effects or unrelated variables that preserve phase between sectors. The two stars are similar and the two paths are correlated. Do not infer retrograde motion from this result alone.

[Observation identifiers and hashes](cmdra_test.csv) · [All scores](cmdra_held.csv) · [Per-star and cycle contributions](cmdra_held_events.csv) · [Trial maxima](cmdra_maximum.csv) · [Sector plot data](cmtrace.csv)

### Verification

I recomputed the crossing selections and scores of all 216 comparisons with direct projected positions. The independent code reproduced the four threshold passes. A check on 192 sample phases in training agreed with the difference-array computation. Both checks reuse the data and do not replace independent verification. The original authorship and catalog status of any such orbit require further checks.

    python cmdra.py test
    python cmjudge.py --test
    python cmdra.py search
    python cmverify.py
    python cmplot.py

The final command alone regenerates the chart from the published table. Original observations by NASA TESS via MAST.
