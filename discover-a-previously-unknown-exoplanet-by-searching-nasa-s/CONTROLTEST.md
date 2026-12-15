# Forecasts on withheld Kepler dates recover 29 of 32 known companions

The earlier comparison measured periods against catalog values. Here the [leading predictions published in advance](BEATLOCK.md) are tested against actual dimming in quarters 1, 4, 7, 10, 13 and 16. These controls were chosen because a hidden companion fell in a period band predicted by its neighbor's timing variations. The timing catalog includes the full mission, so even the search forecasts are conditional on earlier published work.

![Scores for the six cases with different schedules](controldates.png)

| Schedule | Fields | Usable windows | Median score | Pass basic checks |
|---|---:|---:|---:|---:|
| Training fit allowing timing shifts | 32 | 639 | 11.09 | 29 |
| Training fit with constant period | 32 | 632 | 10.98 | 29 |
| Published linear period and epoch | 32 | 630 | 11.69 | 32 |
| Published individual transit times | 28 | 490 | 13.05 | 27 |

The first two rows are forecasts. The other two use previously published measurements of the hidden objects, including the reserved dates, and were added to diagnose missed signals. The last row is limited to the subset with usable [individual timings](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/ApJS/225/9/table3). For those two diagnostic rows keep the transit width from the first forecast and measure at the reference times. Catalog epochs and periods are from [Lissauer et al.](https://iopscience.iop.org/article/10.3847/PSJ/ad0e6e). All methods use the same [188 products](beatctrl_test.csv), including 617,156 usable samples. Each measurement requires usable center and side intervals after masking other signals. Coverage can change with timing.

A basic pass requires at least three windows dim in both reductions, coverage of two or more quarters, a weaker score of at least 3.5, and at least 2 after dropping the strongest event in each reduction. These controls do not enter the survey-wide statistical threshold. They cannot measure the rate of false alarms on other stars.

## Where timing mattered

* The flexible training fit raised the held score of Kepler-279 d from 3.15 to 7.44 in seven windows. Kepler-59 b went the other way, from 5.25 to 3.05. The adjusted schedule for Kepler-59 b differed from the published linear schedule by a median of two hours. Both training strategies recovered the same number of companions overall.
* For Kepler-1178 b, both training forecasts had a weaker score of 2.13. Using the catalog time and period gave 3.85. Median absolute timing difference on the nine original windows was 39 minutes. This is a marginal case, sensitive to which exposures are included.
* Kepler-396 c reached the maximum contribution of five in both products in each of its two valid windows. The schedule missed the three-event requirement. The published linear ephemeris yielded four usable windows. A large numerical score cannot replace adequate coverage.

[All results](beatdiagnose.csv) · [Individual windows](beatdiagnosewindows.csv) · [Earlier control selection and training](BEATCONTROLS.md)

## Reproduce

Check the saved measurements and plot offline.

    python beatdiagnose.py --offline
    python controldates.py

Rebuild the control test from the archives in a fresh checkout.

    python beatfetch.py test --controls
    python beatdiagnose.py --fetch
    python controldates.py
