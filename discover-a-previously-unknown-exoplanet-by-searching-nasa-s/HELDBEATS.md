# Kepler timing search on the reserved quarters

**The only field with a statistical pass is [KOI-1546](SLOPE1546.md), already associated with an eclipsing binary.** There is no new planet claim. Every other search field scored below 2.5 in both directions when judged by the weaker product. The method recovered [29 of 32 selected known companions](CONTROLTEST.md) under the basic tests.

![Scores where the period was chosen and on other dates, and timing prediction by local slope](heldbeats.png)

## Results without moving a transit

I evaluated the [456 recorded predictions](BEATLOCK.md) on [437 products](beatfiles_test.csv) from quarters 1, 4, 7, 10, 13 and 16. This gives 1,441,446 clean samples and [10,756 windows](beatevents.csv). The 44 search stars account for 6,622 windows. The catalog timings used to choose the frequency bands span the mission. The test reserves flux measurements conditional on those timings.

| KIC | Training rank | Period (d) | Dim in both / usable | Held score | First choices ≥ | All choices ≥ |
|---|---:|---:|---:|---:|---:|---:|
| 5475431 | 1 | 1.82325 | 86/96 | 12.53 | 35 | 41 |
| 5475431 | 2 | 0.45729 | 234/469 | 6.06 | — | 2,829 |
| 5475431 | 3 | 1.37194 | 51/55 | 11.31 | — | 119 |
| 9662811 | 1 | 83.08950 | 2/4 | −0.61 | | |
| 8313667 | 1 | 40.57141 | 1/8 | −1.21 | | |
| 6779726 | 1 | 90.48993 | 3/5 | −0.84 | | |
| 4242147 | 1 | 14.98955 | 11/29 | −1.48 | | |

The last columns show how many of [8,192 shifted searches](beatmax.csv) had a maximum at least this large over the search stars and both signs. The cut is 408. The first-choice comparison passes one trial. The broader comparison passes two. One brightening on this same field clears the basic gates but fails the maximum test. See [all counts and scores](beattest.csv). No field survives the [additional](BEATS.md) within-field maximum test after accounting for 44 stars. The [largest 32 draws per field](beattails.csv) suffice to verify that threshold.

The 1.82325-day prediction tracks an older 0.911694-day pipeline detection. The 1.37194-day period is nearly three times the second choice, but that arithmetic alone cannot identify its source. [A follow-up using only data outside each dip](TWOWAVES.md) reproduces both signals and checks sensitivity with injected transits.

## Testing an explanation for the apparent timing changes

On training quarters, fit the timing deviations as a line in the brightness slope outside each transit. Freeze the coefficients and predict timings from [the other dates](clocktestwindows.csv). Compare total squared error to predicting the training mean. The right panel shows the smaller improvement in the two reductions, with the training estimate made by leaving out one quarter at a time. Both flux channels use the same exposures.

Of [61 stars](clocktest.csv) with 2,225 held measurements, seven had positive training gains in both products. Only two of these seven improved in both products on held dates. For KOI-1546 the reduction was 49.6% and 49.7% across 431 eclipse times. After subtracting the prediction using corrected flux, the fitted 144.94-day amplitude falls from 1.70 to 0.39 minutes. The timing shifts are substantially predictable from local brightness changes. This test does not identify the physical source of those changes.

## Reproduce

Run offline with the saved events, clock measurements and comparison draws.

    python auditbeat.py
    python clocktest.py --offline
    python heldbeats.py

To get the underlying public data and regenerate the test from the published predictions in a fresh checkout, run the following. The timing step uses the public table linked in [the design](BEATS.md).

    python beattime.py --fetch
    python beatfetch.py test
    python beathold.py
    python auditbeat.py
    python clocktest.py
    python heldbeats.py
