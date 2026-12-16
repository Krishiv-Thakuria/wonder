# Kepler forecasts before opening comparison data

The original [short-period](DAWN.md), [longer-period](RAY.md) and [slope-sensitive](CURVE.md) searches all predict up to four dips and four brightenings per star. The raw and corrected light curves share the same observations. The comparison data are different observing quarters. All forecasts are preserved. The counts below apply only the training thresholds, before any test or rejection of artifacts. The same physical signal can show up in multiple lists.

An [independent audit script](dawnreview.py) checks the membership of each split, uniqueness of file hashes, forecast coverage and the links to the [catalog comparison](RAYCAT.md). After testing it independently reconstructs the scores, quarter coverage, threshold cuts and three-search correction from contributions and null counts. It does not rerun the random rotations. For a full rerun see [the command sequence](CURVE.md).

## Group 1

All 64 fields qualify. There are 2,248,960 training timestamps in 687 files. The 359 comparison files have not been opened at the time of this forecast.

| Search | Dip predictions meeting training cuts | Brightenings meeting training cuts |
|---|---:|---:|
| [Short periods](dawn01_pred.csv) | 42 | 53 |
| [Longer periods](ray01_pred.csv) | 123 | 184 |
| [Longer with local cubic](curve01_pred.csv) | 66 | 144 |

[Fields](dawn01_fields.csv) · [File split](dawn01_index.csv) · [Training hashes](dawn01_train.csv) · [All 1,536 catalog comparisons](ray01_cross.csv)

None has a direct period match within 0.1% among the checked records. Some are already known to be [sensitive to gaps](CURVE.md) or near [ratios with known periods](RAYCAT.md). The large number of brightenings reinforces the need for out-of-sample testing.

    python dawnreview.py 1

### Group 1 comparison

None of the 1,536 forecasts passed. Across all 1,046 files the [audit](review01_all.csv) counts 3,386,727 samples. Of the predictions for dimming that met the training cuts, the largest comparison scores were 3.80 for KIC 5688683 at short periods, 6.49 for KIC 7202957 at longer periods and 3.72 for KIC 5688683 with local cubic fits. Each gives a corrected tail estimate of 1 after accounting for the search. No brightening passed either.

[Comparison hashes](dawn01_check.csv) · [Short](dawn01_out.csv) and [by quarter](dawn01_quarter.csv) · [Long](ray01_out.csv) and [by quarter](ray01_quarter.csv) · [Cubic](curve01_out.csv) and [by quarter](curve01_quarter.csv)

    python dawnreview.py 1 --held

## Group 2

Of 64 targets, 63 have at least nine observing quarters. Only quarter 16 is listed for KIC 7908367, which is excluded. The 683 training files have 2,366,591 samples. The 364 comparison files remain unopened at this forecast.

| Search | Dip predictions meeting training cuts | Brightenings meeting training cuts |
|---|---:|---:|
| [Short periods](dawn02_pred.csv) | 13 | 27 |
| [Longer periods](ray02_pred.csv) | 98 | 146 |
| [Longer with local cubic](curve02_pred.csv) | 53 | 108 |

[Fields](dawn02_fields.csv) · [File split](dawn02_index.csv) · [Training hashes](dawn02_train.csv) · [All 1,512 catalog comparisons](ray02_cross.csv)

No direct 0.1% period match was found in the catalog comparisons. The forecasts include controls and low-scoring trials.

    python dawnreview.py 2

### Group 2 comparison

I opened the 364 comparison files after saving the forecasts. The [audit](review02_all.csv) counts 3,551,610 total training and comparison samples. **No dip passed the three-search correction. One brightening did.** Two results deserve a closer look.

* The cubic-fit dip at 22.916192 days on KIC 6587002 (Kepler-196) has positive contrasts in all four contributing held quarters. It scores 4.16 with depth about 125 ppm. Eight phase-shift maxima reached its score. It passes the individual search criterion, then misses the combined threshold with an adjusted tail of 0.0653. This is exploratory.
* The longer-period brightening at 41.029471 days on KIC 7609553 (Kepler-1387) scores 5.30, positive in all five contributing quarters. Two trial maxima reach it. Its combined tail is 0.0218. The [cross-check](ray02_cross.csv) shows every predicted window overlaps the schedule of Kepler-1387 b in the time-overlap comparison. The period is about 18 times that planet's period. A sign reversal near known masked transits warrants checking.

[Comparison files](dawn02_check.csv) · [Short](dawn02_out.csv) and [by quarter](dawn02_quarter.csv) · [Long](ray02_out.csv) and [by quarter](ray02_quarter.csv) · [Cubic](curve02_out.csv) and [by quarter](curve02_quarter.csv)

    python dawnreview.py 2 --held

## Group 3 forecasts

Of the next 64 systems, 63 have the required coverage. The three searches used 2,305,032 usable samples from 667 training files. For Kepler-379, quarter 2 has no rows with zero quality flags. I corrected the loader to preserve the hash and record zero usable samples for a fully flagged file. The assignment of quarters is unchanged. The split reserves 355 comparison files. I have kept these closed for this search until the predictions are published.

The [short](dawn03_pred.csv), [long](ray03_pred.csv) and [cubic](curve03_pred.csv) searches each supply 504 predictions including controls. None of these 1,512 predictions directly matches a catalog period in the [period comparison](ray03_cross.csv). The eligibility cuts retain 31 dimming and 37 brightening predictions in the short search, 84 and 152 in the long search, and 37 and 130 in the cubic search. These are training results only.

[Fields](dawn03_fields.csv) · [Quarter assignments](dawn03_index.csv) · [Checksums](dawn03_train.csv)

    python dawnreview.py 3

### Group 3 comparison

None of the 1,512 saved predictions passed the corrected comparison, in either sign. I retrieved all 355 comparison files after [saving the predictions](https://github.com/Krishiv-Thakuria/wonder/tree/202d81610ababbcf41caf583d4d1b45edf332fd8/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). Training and comparison together include 3,466,752 usable exposures for the 63 systems. These tests cover a limited set of signals. They do not rule out other planets.

[Final review](review03_all.csv) · [Comparison files](dawn03_check.csv) · [Short](dawn03_out.csv) and [by quarter](dawn03_quarter.csv) · [Long](ray03_out.csv) and [by quarter](ray03_quarter.csv) · [Cubic](curve03_out.csv) and [by quarter](curve03_quarter.csv)

    python dawnreview.py 3 --held

### Group 4 forecasts

The 62 eligible systems supply 2,288,751 usable measurements for the search across 652 training files. The [short](dawn04_pred.csv), [long](ray04_pred.csv) and [cubic](curve04_pred.csv) searches each supply 496 predictions including controls. None of these 1,488 predictions directly matches a catalog period in the [period comparison](ray04_cross.csv). The training cuts retain 22 dimmings and 19 brightenings in the short search, 54 and 136 in the long search, and 43 and 109 in the cubic search. The 353 comparison files for the eligible systems remain unopened.

[Fields](dawn04_fields.csv) · [Quarter assignments](dawn04_index.csv) · [Checksums](dawn04_train.csv)

    python dawnreview.py 4

### Group 4 comparison

None of the 1,488 predictions passed, including the brightening controls. I retrieved the 353 comparison files after [publishing the predictions](https://github.com/Krishiv-Thakuria/wonder/tree/8828a0806f4bc39ec06f0e012df6cffc6c89cdaf/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). Across both sets the 62 systems have 3,438,766 usable measurements. The smallest adjusted tail among the 119 eligible dimmings was 0.849. These data give no compelling new lead under this test.

[Final review](review04_all.csv) · [Comparison files](dawn04_check.csv) · [Short](dawn04_out.csv) and [by quarter](dawn04_quarter.csv) · [Long](ray04_out.csv) and [by quarter](ray04_quarter.csv) · [Cubic](curve04_out.csv) and [by quarter](curve04_quarter.csv)

    python dawnreview.py 4 --held

### Group 5 forecasts

The final group has 60 eligible systems. The three models each supply 480 predictions from 2,162,240 usable measurements across 609 training files. No prediction directly matches a catalog period under the [comparison rule](RAYCAT.md). The short search retains 24 dimmings and 17 brightenings at the training cut, the long search 54 and 108, and the cubic search 43 and 110. The 328 comparison files for eligible systems remain unopened.

[Short predictions](dawn05_pred.csv) · [Long predictions](ray05_pred.csv) · [Cubic predictions](curve05_pred.csv) · [Period comparison](ray05_cross.csv) · [Fields](dawn05_fields.csv) · [Quarter assignments](dawn05_index.csv) · [Checksums](dawn05_train.csv)

    python dawnreview.py 5

### Group 5 comparison and final tally

After [publishing the last forecasts](https://github.com/Krishiv-Thakuria/wonder/tree/0f578f548d8da6e2bc7b90cd4d0d864128c6a3ff/discover-a-previously-unknown-exoplanet-by-searching-nasa-s), I retrieved 328 comparison files. Across both sets there were 3,259,128 usable measurements for 60 systems. All 121 eligible dimmings had an adjusted tail of one. No prediction in either direction passed.

[Final review](review05_all.csv) · [Comparison files](dawn05_check.csv) · [Short](dawn05_out.csv) and [by quarter](dawn05_quarter.csv) · [Long](ray05_out.csv) and [by quarter](ray05_quarter.csv) · [Cubic](curve05_out.csv) and [by quarter](curve05_quarter.csv)

    python dawnreview.py 5 --held

Across all five groups, 312 systems yielded 7,488 predictions across three related models. Among 787 dimmings that passed training, zero cleared the full comparison rule. The only pass came from a brightening on KIC 7609553 in group 2. The [search out to 350 days](FAR.md) uses these same systems.
