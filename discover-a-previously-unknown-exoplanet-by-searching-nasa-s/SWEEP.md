# Search outside the recent trigger list

The fixed [input list](batch.tsv) contains 480 stars with at least four qualifying sectors, sampled from 1,395 eligible stars and ordered by estimated noise. Selection in quiet.py uses SPOC noise estimates and light curve lists from sectors 98–109. It excludes exact TIC matches from our ExoFOP, composite planet and recent single-sector threshold crossing lists. The list could still include previously reported objects. Columns give TIC, median two-hour noise, median TESS magnitude and a comma-separated product list.

## First 72 stars

Run in the challenge folder with README dependencies. This downloads about 550 MB. Use a clean directory without other light curves for these targets.

```sh
python sweep.py batch.tsv 72
python vetquiet.py batch.tsv 72
python waves.py
```

The search reserves each last sector, folds binned ten-minute photometry from the others on periods from 1.25 to 30 days, then measures the six strongest separated predictions in the reserved sector. The .out fields are TIC, period, epoch, duration, BLS score, followed by count, depth and white-noise score for training, reserved and all-sector half-phase windows. Times are in days and depths in ppm. The held sector contributes to the initial noise selection. Ranking uses held scores, so fresh verification is necessary.

[First 72 results](first72.csv) includes 61 peaks after basic coverage, duration and positive test-score cuts plus local baseline checks. Train, test and half use approximate white noise. Stat and rawstat divide mean local depth by its standard error across events in corrected and raw aperture flux. Weak is the lowest corrected statistic dropping one event. Valid and held describe usable local windows and mean depth in the reserved sector. Multiple peaks can arise from a single variable star.

Several apparently strong repetitions fail a simple isolation check. TIC 166713554 shows a wave near six times the frequency of its proposed 7.04-day orbit. TIC 65324756 shows a wave near seven times that of its 4.52-day orbit. Both waves are visible with the predicted dips excluded. TIC 241528192 has a wave near 35 times its proposed orbital frequency and a strong brightening halfway between predicted dips. These patterns make all three poor planet leads. They motivate modeling variability and testing older data.
