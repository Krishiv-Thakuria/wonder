# Can we predict both dips without using the dips?

**Yes.** Every statistical pass in the [Kepler timing search](HELDBEATS.md) lies on one field. Two brightness cycles already present in the Kepler record explain the depth of both signals. We retire both as leads.

![One dot per held event on KOI-1546, showing measured depth against an estimate based only on neighboring dates](twowaves.png)

The plot uses parts per thousand, with a positive depth when the middle is fainter. The diagonal indicates equal depths. Each quarter has its own model. The scatter includes changes in local contrast from one predicted date to the next. Correlations between the measured and modeled depths are 0.95 and 0.92. Shared comparison intervals can contribute to correlation.

## Test each forecast separately

Start with the known transit masks in the original test, including the 0.91756808-day eclipse. Preserve each [reserved event center](beatevents.csv). Remove all data within 0.70 trial durations of every predicted center for that forecast, including incomplete windows. Fit a piecewise linear baseline with knots roughly 2.5 days apart and four sine and cosine harmonics at each of two periods. One period comes from the eclipse timings and the second is the [0.911694-day pipeline period](SLOPE1546.md) from the first twelve quarters. Reject residuals above five robust standard deviations in either channel in three passes. The models use no adjustable periods. This is a diagnostic chosen after observing the tests.

Measure the same local contrast on the observed and modeled data with the original shoulder interpolation. Average the differences across dates. The numbers below are in parts per million. The ± values are standard errors across events, which may share systematic variation. These are direct contrasts with no clipping or normalization by local variability. They need not scale with the original scores.

| Trial (days) | Events | Corrected flux loss | Remaining with eclipse alone | Remaining with second period alone | Remaining with both | Remaining in raw flux with both |
|---|---:|---:|---:|---:|---:|---:|
| 1.82325 | 96 | 2,009 | 1,455 | −227 | −66 ± 53 | −53 ± 52 |
| 1.37194 | 55 | 6,233 | 3,298 | 676 | 36 ± 142 | 10 ± 140 |
| 0.45729 | 469 | 232 | 566 | −305 | −158 ± 44 | −157 ± 43 |

The last trial failed the original shifted comparison. The negative residual illustrates an imperfect background fit. The [event table](twowaves.csv) includes two and eight harmonics per frequency as sensitivity checks. The residuals for the first two rows are 72 and −24 ppm with two harmonics and −72 and 39 ppm with eight.

## Would a genuine extra dip survive?

I added 200 ppm boxes exactly on the predicted schedules. The injected samples are entirely excluded from the background fit, so its coefficients are unchanged. The local contrasts recover 192 and 194 ppm on average for the two statistical passes. The original event grid rounds the center to the nearest sample of a 0.01-day grid before applying the timing template, while the injected boxes use continuous time. This check measures response at the selected periods and durations only. It cannot exclude other planets in the field or assign each wave to a particular star.

    python twowavesplot.py

The plot and summary work offline. Recompute the event table in a clean copy using the public Kepler data.

    python beatfetch.py test
    python twowaves.py
    python twowavesplot.py
