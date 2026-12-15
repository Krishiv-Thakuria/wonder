# An independent spacecraft check with CHEOPS

**Forty-one published predictions could have three or more transits inside CHEOPS visits.** The next question is how many of those times have usable exposures. CHEOPS does not observe continuously between the start and end of a visit. The visit records alone cannot establish a transit.

## Match the two earlier searches to public observing times

From 9,062 visits marked as published in the [CHEOPS archive](https://cheops.unige.ch/archive_browser/), find the nearest of [525 targets](cheopsfields.csv) in a set of six search tables. Require a separation below 30 arcseconds and a listed light curve. Use positions from the K2 host lists and, where needed, the [ExoFOP TOI table](https://exofop.ipac.caltech.edu/tess/). These nominal coordinates suffice for an archive search. They cannot resolve blended stars. [187 visits](cheopsvisits.csv) match 17 fields. Neither TOI-1438 nor TOI-6257 has a matching visit.

The [502 rows](cheopsplan.csv) retain the periods, epochs, durations and signs in the source forecasts, including [both predictions](BACKLOCK.md) for each reverse search trial. Count distinct cycles with the predicted center between the beginning and end of any visit. Dates are in days relative to BJD 2457000. No fit to the new telescope is permitted. No photometry on these 17 targets entered this stage.

| Minimum coverage required on three distinct cycles | Dips | Dips and brightenings |
|---|---:|---:|
| Center alone | 23 | 41 |
| Center plus 0.65 durations each side | 17 | 29 |
| Center plus 1.65 durations each side | 14 | 26 |

The first criterion chooses the test set. Its five fields are HIP 41378, GJ 9827, WASP-85 A, K2-155 and K2-266. There are 130 visits. HIP 41378 alone contributes 16 trials from the [K2 search](MISSIONS.md). The original two spacecraft can have poor phase agreement. A match to independent photometry would need source checks, a physical explanation and a fresh look for previously reported signals.

SHA-256 of cheopsplan.csv

    7b69eb1bec7db8796e2b944f19152dc1e2c6faacdf4835da097587b0c000e904

## Test specified before retrieving those five fields

1. Use the public DACE default aperture. Retain finite positive flux with zero event code, finite roll angle and a positive uncertainty. Apply the [existing transit masks](cheopsmasks.csv) with the K2 mask rule. Use raw flux normalized per visit. A retrieval test on an unrelated 55 Cnc visit showed that the normalized and raw series were proportional. They must not count as independent.
2. At each center, estimate depth in a box one duration wide, using the intervals 0.7–1.7 durations away on both sides. Fit a line in time jointly with the box. In a second fit include the first and second harmonics of spacecraft roll angle. Require at least six samples and at least 15% of a duration in each of the three intervals. Reject singular fits. For duplicate coverage use one event per cycle and one per visit, preferring the most complete minimum count.
3. Repeat these measurements throughout each visit on a two-minute grid. Require at least 12 valid alternative centers. Standardize each depth against the median and robust scatter on that visit, with a floor at the median formal error. Clip each contribution to ±5. Sum the signed measurements over visits, divide by the square root of the count and use the lower score of the two fits.
4. Generate 8,192 alternatives by drawing a valid center within each same visit, sharing the random quantile across forecasts using that visit. Compare to the maximum over both signs and all eligible trials. Require a score of at least 3.5, at least three distinct events positive in both fits, at least 2 after dropping the strongest in each fit, and no more than 408 shifted maxima reaching the actual score. This comparison conditions on available visits. It cannot account for every systematic effect or prior search.
5. Report lost coverage, brightenings and negative results. A pass indicates a signal to investigate. Independently check exposure anomalies, known target timings, stellar variability, other sources and literature before interpreting a transit.

## Reproduce

    python cheopssample.py

This rebuilds the forecasts and masks from the saved metadata and earlier prediction tables. A fresh archive query with the following command can change the survey as data are released. Use a separate checkout for the query and keep the committed snapshot for the experiment.

    python cheopssample.py --fetch

Download the qualifying public visits from the committed snapshot using the direct public API described by the [DACE client](https://pypi.org/project/dace-query/). The script verifies the file key and time range. It saves numerical arrays and file hashes locally.

    python cheopsfetch.py

Credit to the CHEOPS mission, the contributing observing teams, the [CHEOPS archive](https://cheops.unige.ch/archive_browser/) and the [DACE platform](https://dace.unige.ch/). See the [CHEOPS public data guidance](https://cheops.space.unibe.ch/fr/science/using-cheops-public-data) for publication acknowledgments and coordination.
