# Predictions for the remaining Kepler quarters

**There are 312 timing predictions to check.** From the [80 orbital gaps](CHAINS.md), 78 had training dates. KIC 10788461 has only quarter 10 in the [Kepler light curve directory](https://archive.stsci.edu/missions/kepler/lightcurves/0107/010788461/). That quarter is reserved. I kept both proposed periods on the list but flagged all eight period range and sign combinations as unfilled. This exclusion follows from file availability. No reserved measurements were needed.

The [509 training products](chainfiles_train.csv) give 1,736,310 clean samples across 50 stars. The [frozen table](chainclocks.csv) has 156 dips and 156 rises from [15,003 windows](chainwindows.csv.gz). Half of each sign comes from the narrow range within 0.1% of each estimate. The wider range extends to 1%. Peaks at similar periods in both ranges can come from the same measurement.

| KIC | Range | Period (days) | Dim in both / usable | Score |
|---|---|---:|---:|---:|
| 8613535 | Wide | 12.60609 | 22/30 | 5.37 |
| 10793172 | Narrow | 9.84867 | 39/53 | 5.31 |
| 11442793 | Wide | 29.36124 | 14/14 | 5.22 |
| 10793172 | Wide | 9.84878 | 39/54 | 5.14 |
| 6849310 | Wide | 6.43451 | 65/97 | 5.12 |

The highest brightening score is 5.92 at 11.53426 days on KIC 11442793. The top dimming is below that comparison. The [prior pipeline screen](chainoverlap.csv) checks against [724 earlier Kepler detections](chaintce.csv) in four deliveries. No period matches within 0.1%. Two dimmings and one brightening on KIC 11968463 overlap a 0.64674-day detection on at least half their measured windows. All three stay in the comparison. The screen does not establish novelty.

SHA-256 of chainclocks.csv

    eb0944bbf8b8eb3b4a244e25ef34d21603c088c2ac34e5f7137338c239a9264d

The [original test](CHAINS.md) reserves quarters 1, 4, 7, 10, 13 and 16. Check the archive and timing comparisons offline.

    python chaincheck.py
    python chaintce.py

To repeat from the public measurements, use a clean checkout. The optional cloud switch reads from the [MAST public AWS copy](https://outerspace.stsci.edu/spaces/MASTDATA/pages/200213272/Data%2BCollections%2BOn%2BThe%2BCloud). I used it after interrupted requests at the main archive. KIC 3128552 quarter 2 gave the same file SHA-256 from both locations. The download comparison included only that one duplicate. The original archive and cloud listings agree on the single quarter for KIC 10788461.

    c++ -std=c++17 -O3 beatgrid.cpp -o beatgrid
    python chainfetch.py train --cloud
    python chainscan.py
    python chaincheck.py
    python chaintce.py --fetch
