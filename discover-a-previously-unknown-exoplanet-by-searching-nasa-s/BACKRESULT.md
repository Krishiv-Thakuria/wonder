# Can TESS predict earlier transits in K2?

**No predicted dimming passed either survey comparison.** All 254 K2 light curves were available after retries. The only statistical pass was a brightening on one star, repeated under two treatments of the same exposures. This is a negative result for the [recorded forecasts](BACKLOCK.md).

![Broad increase in brightness in one field and a four-cycle eclipse alias in another](backsummary.png)

## All 4,064 schedules

The [254 K2 products](backk2files.csv) yield 241,927 window measurements across 16,256 tests. Windows across different predictions, timing fits and flag treatments can share the same exposures. The [archive manifest](backarchive.csv) lists the compressed test and event tables with checksums. Each forecast has two versions of its timing and two choices about including EVEREST outlier flags.

Require four usable windows spanning three campaign blocks, three events with the expected sign in both flux reductions, score at least 3 and score at least 2 after excluding the largest contribution in each reduction. Then require at most 408 of 8,192 [survey maxima](backmax.csv) to reach the score in the relevant comparison. Both signs enter each maximum. The full details are in the [original test](FLAGGED.md).

| Comparison | Sign | Tests | Pass basic gates | Pass survey comparison |
|---|---|---:|---:|---:|
| First choice | Dimming | 1,016 | 2 | 0 |
| First choice | Brightening | 1,016 | 2 | 0 |
| All ranks | Dimming | 8,128 | 25 | 0 |
| All ranks | Brightening | 8,128 | 36 | 2 |

The first-choice rows are subsets of the all-rank rows. The 409th-largest simulated maxima were 12.90 and 15.84. The 25 dimming tests clearing basic gates reduce to 13 distinct forecasts on 11 fields. Strongly variable stars dominate the comparison. Failure here does not exclude weaker planets.

## Why the leading patterns are unconvincing

* **EPIC 201160662.** Rank seven among rises, original timing, period 1.540895 days. All 50 measurements brighten in both products and the score is 17.25. Exactly 205 shifted maxima meet or exceed it. Both flag policies give identical statistics. On the [complete phase curve](backrise.csv), the trial marks the crest of a broad variation in brightness. The shaded strip is the trial interval, with median flux and 16th to 84th percentile band in 100 bins. No transiting planet is inferred.
* **EPIC 210935498 and 210463428.** [Intervening minima](BACKCYCLES.md) show that the apparent repetitions are subsets of faster cycles. The strongest fading score, 9.24, is exceeded or equaled in 5,207 of the 8,192 all-rank comparisons.
* **EPIC 220598367.** The fifth dip, with TESS-refined timing and outlier flags included, scores 7.66 at 1.317122 days. [Earlier work](https://arxiv.org/pdf/1907.10806#page=18) identifies a 5.27-day binary in this field. Split the 50 predicted centers into [four groups](backfour.csv) using cycle number modulo four. One group has 13 of 13 dimmings, all within 1.14 hours of [catalog entry 1036](backbinary.csv) for the secondary eclipse. The other groups have 6 of 12, 6 of 12 and 6 of 13. Only one group shows a consistent dip. Excluding flagged exposures gives a score of 2.53.

## Reproduce

The first commands verify the [saved event tables](backarchive.csv), decisions and shifts, then summarize the tests and regenerate the figure.

    python auditback.py
    python backsummary.py

For the underlying public K2 measurements run in a fresh checkout. If an archive connection drops, repeat the first command. It uses the cached completed files.

    python holdback.py
    python auditback.py --pack
    python backsummary.py --fetch
    python backcycles.py

Credit to the NASA Kepler and K2 missions, [MAST](https://archive.stsci.edu/) and the [EVEREST team](https://archive.stsci.edu/hlsp/everest).
