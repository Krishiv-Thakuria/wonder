# Predictions from K2 before inspecting TESS

The [K2-only search](TWO.md) finished on 284 campaign files. The original search produced **2,000 trial clocks** and the additional pointing correction produced **1,937**. A star can contribute up to eight dips and eight brightenings per method. They include known instrumental effects, plausible catalog overlaps and weak signals. Counts here are predictions to test, not counts of planets.

[Original list](k2predictions.csv) · [Supplemental list](driftforecast.csv) · [K2 files and hashes](twofiles.csv) · [Coverage](k2coverage.csv) · [Compressed original event scores](k2clock.csv.gz)

There were 787,600 quality-zero samples with finite times and both measured fluxes. After the masks and cuts the original search kept 710,657. All campaign coordinates were within 6.62 arcsec of the listed target. The original run yielded peaks in 125 of 126 fields. Neither campaign of HD 73344 provided 750 good samples. The additional reduction yielded peaks in 122 fields. EPIC 211336288, EPIC 211413752 and EPIC 211843564 also fell out, and EPIC 211305568 had only one brightening. The TESS file list remains unchanged.

## What the spacecraft explains

With the first 31 fields included, the [12-cadence test](ROLL.md) gives these counts over all the highest-ranked peaks. Close here means within 0.2 percent of an integer multiple of 12 long exposures.

| Reduction | Sign | Fields | Close | Score at least 8 | Of those, close |
|---|---|---:|---:|---:|---:|
| Initial | Dip | 125 | 101 | 39 | 36 |
| Initial | Brightening | 125 | 85 | 23 | 19 |
| Subtract repeating signal | Dip | 121 | 61 | 5 | 4 |
| Subtract repeating signal | Brightening | 122 | 43 | 2 | 1 |

The supplemental procedure substantially reduces the high scores and proximity to the expected instrumental periods. It may also erase real planets. The remaining strong, apparently unrelated peak in the second pass has another explanation.

## When 87 seconds matter

The leading dip in EPIC 211808055 scores 9.04 in the first search and 8.09 in the second, at 3.3723705 days. The [NASA K2 catalog](https://exoplanetarchive.ipac.caltech.edu/docs/API_k2pandc_columns.html) lists two sets of transit times and periods for EPIC 211808055.01. The default 3.383-day period and an alternative of 3.38199819 days differ by 86.56 seconds per orbit. The default mask allowed portions of the known signal through in campaign 18.

Of [ten trial windows](epic211808055.csv), all five in campaign 18 fall within an hour of the alternate prediction and more than seven hours from the default prediction. Those five supply 81 percent of the positive score contribution. The other five, all from campaign 5, score just 2.42 by themselves. The evidence favors leakage of an existing signal over an additional planet.

Check every original trial window against [568 available ephemerides](k2clocks.csv) on these stars. Flag if one ephemeris overlaps at least three measured windows within half the sum of the durations and accounts for at least half the sum of positive contributions after applying the search sign. The check with [reported durations](epicmeasured.csv) flags 13 predictions, all toward EPIC 211808055. Using the search's [2.5-hour fallback](epicmatches.csv) for missing durations also flags two brightenings around EPIC 211305568. That width is over half its catalog period for entry .02, so these last two overlaps carry little weight. Overlap flags, especially for brightenings, are cautions about timing. They cannot prove a common origin. The predictions stay in the test.

## Fixed files

SHA-256 of the first list is `38134a56e23efc3211321b876e36535fb2f3ddbd672f3926d4fcb566d1d00ada`. SHA-256 of the supplement is `e3082bddb416b313cee5270d7a6ef2045e666b87011d3567e9317d2a40ab47ab`. The [frozen test plan](TWO.md) uses the weaker of raw and corrected TESS scores at the published clock. The supplemental candidates must compete against all ranks and signs from both methods.

## Recovery benchmark on the full 35 controls

Search the real spacecraft observations with known planet times and period exclusions removed, following [the benchmark design](TWO.md). Measure both period proximity and overlapping timing at both ends of the K2 baseline. No selected TESS exposures entered this calculation.

| Reduction | Leading period | Any period | Leading timing | Any timing |
|---|---:|---:|---:|---:|
| [Original](controlsk2.csv) | 19 | 22 | 17 | 19 |
| [Supplement](driftcontrol.csv) | 21 | 26 | 19 | 21 |

The [paired results by rank](pairsk2.csv) show that subtracting the repeating pattern brings back K2-332 b and K2-345 b and moves K2-200 b from seventh to first. Missing a known planet is common under these cuts. Only a portion of those recovered here are likely to give useful predictions years after K2, and these controls include the earlier 16 used for development.

## Reproduce from this folder

With the README dependencies installed, the audits recalculate the diagnostics from the published tables. The K2 clock audit also verifies every original predicted event time within half a grid cell, the two-campaign support and each combined score. The third command checks both recovery benchmarks. The next two recompute the catalog matches. The final synthetic check runs without any archive data.

    python auditk2.py
    python unionk2.py
    python comparek2.py --all --offline
    python epock2.py
    python epock2.py --measured
    python testmission.py

To rerun from the public K2 observations with the same manifest in a clean clone, first download and compile. Repeat the download if necessary. The before-test option checks for absence of the 540 TESS files in the local compact cache and generates the compressed scores. Use the earlier offline commands after rebuilding. The archive option to epock2.py can refresh catalog timings and might change the comparison.

    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python testk2.py
    python campaigns.py
    python k2search.py
    python blindk2.py
    python driftk2.py --known
    python driftk2.py
    python comparek2.py --all
    python auditk2.py --before-test
    python epock2.py --example

Only after the K2 lists are public, run the locked evaluation. The fetch command can resume. It should retrieve 540 files. The supplement uses exactly the same TESS shifts, taking the maximum over both lists for each trial.

    python tesspredict.py --fetch
    python tesspredict.py
    python tesspredict.py --extra
    python tesspredict.py --controls

[What happened when the same contaminant reached TESS](LEAKBOTH.md) includes the 8.47-day trial and its two strongest events.

[An eight-window TESS match near a different eclipsing neighbor](ECLIPSE866.md) disappears after subtracting the repeating brightness pattern learned from other dates.
