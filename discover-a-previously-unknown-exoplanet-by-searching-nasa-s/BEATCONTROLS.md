# Do changing transit times help find planets?

![Published transit times of four comparison planets](beatadjust.png)

The [timing search](BEATS.md) allows a planet's transits to arrive early when its neighbor's arrive late, and vice versa. Here I also ran a strictly periodic search with the same data, masks, duration grid and frequency intervals. Each search optimizes epoch and period separately. They compete on the same stars with the same flux measurements.

## What is being tested

The 32 controls were selected because a reported companion period falls in one of the twelve predicted bands. Selection makes the group especially favorable. The search has to find the correct band, period, duration and phase from the light curves with all other catalog transits masked. It never receives the companion's epoch. Six quarters of flux remain reserved. The earlier timing catalog spans all quarters.

For a period match require agreement to 0.1%. For a timing match also require the nearest forecast window to overlap at least 75% of the companion's usable published transit centers, with tolerance half the sum of the durations. The reference times are from [Holczer et al., table 3](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J%2FApJS%2F225%2F9), excluding outliers, overlaps and flagged timing measurements. Four objects lack usable centers in this comparison. Only the period test applies to those four. The measurement comparison uses overlapping observations, so it cannot confirm a discovery.

The plot shows four cases selected from the first group of controls in which an adjusted forecast won. Each green label gives the median absolute timing error in minutes before and after allowing a timing variation. Lines connect predictions at published events. Kepler-54 b goes from 44 to 12 minutes. Kepler-279 d goes from 100 to 39. The independently fitted linear prediction is the zero line in each panel.

## Results on real observations

The sample contains 1,201,026 usable measurements in 353 training products. Both searches recovered the reference period on 32 of 32 controls. Both had sufficient timing agreement for 28 of 28 with measured times. Under the broad overlap criterion, the prediction windows intersected the reference windows for all 1,835 retained events. These are comparisons of ephemerides, not 1,835 independent detections or measurements of precision.

The median of each object's median absolute timing error improved from 28.8 to 25.0 minutes. Six of 32 favored a varying schedule. Five have usable measured centers. The four shown above improved. For Kepler-32 c the error worsened from 16.1 to 25.8 minutes. The sixth, Kepler-59 b, had no usable reference times here. The other three with missing times were K01628.03, K00314.03 and K02298.02.

## Added-noise stress test

Add two deterministic realizations of Gaussian noise to each real light curve, identical in the raw and corrected channels. The added noise per measurement in ppm is

    catalog_depth_ppm * sqrt(700 * duration_days / (period_days * 0.020434)) / 10

This gives an idealized box signal-to-noise of ten against the new noise alone for 700 days of coverage. Real coverage, timing shifts, baseline estimation and the original measurement noise affect the result. It uses the known object's properties only to choose the noise scale. Compare each top dip with the same criteria. If the wider search already chooses a periodic model, that model also wins the periodic subset. Otherwise rerun the restricted search. These are paired challenges to the same data. Two realizations per star are insufficient for a precise sensitivity estimate.

| Added-noise recovery | Fixed period | Timing variation allowed |
|---|---:|---:|
| Period within 0.1% | 50/64 | 52/64 |
| Period and timing agree | 44/56 | 45/56 |

The timing comparison gained two successes and lost one. A one-case change in this small paired stress test provides little evidence for a sensitivity advantage. Both models remain in the original search.

## Reproduction

* [Training file ledger](beatctrl_train.csv)
* [Best fixed predictions](beatfixed.csv) and [best predictions allowing timing variations](beatadaptive.csv)
* [Comparison with measured times](beatcomparison.csv) and [four plotted series](beatobserved.csv)
* [All added-noise tests](beatnoise.csv)

From a clean checkout run the first three commands for the published tables. The rest fetch and reanalyze the comparison sample. For a different version of the catalogs, use a separate folder.

    python checkbeats.py
    python beatnoise.py --offline
    python plotbeat.py --offline
    c++ -std=c++17 -O3 beatgrid.cpp -o beatgrid
    python beatlist.py --fetch
    python beattime.py --fetch
    python beatverify.py --times-only
    python beatfetch.py train --controls
    python beatcompare.py
    python checkbeats.py
    python plotbeat.py
    python beatnoise.py
