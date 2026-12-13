# Secondary timing test

The development screen suggested a daily signal. This additional protocol is written before opening either primary holdout. It does not alter the two primary tests. The aim is to separate broad spatial geometry from a precise directional effect at a daily lag.

Restrict the test to tracks sampled every 0.8–1.2 hours, with the same usable forecast origins as before. For each forecast compare the bearing from the current position to the corresponding position one, two, through seven days earlier with the bearing to the point one interval later on that past day. Subtract the first unit vector from the second. A wider version brackets the same interval from one step earlier to two steps later. Require both historical fixes of a pair within 0.55 nominal intervals of their target times and in increasing order. Divide sums by seven, allowing zero for missing pairs. No intermediate locations are interpolated.

The reference is the frozen stack forecast. Estimate just two real additive coefficients from its development residuals for the two bearing differences, clipping the final mean to the unit disk. Compare with two controls trained the same way on the same development set.

* Use the direction of the past displacement itself over the corresponding short and wide intervals, ignoring where the animal is now.
* Apply the fitted bearing-difference rule at offsets of −8 through +8 nominal intervals, including the zero-offset prediction. Compare zero with the mean loss for ±4, ±6 and ±8 intervals. Report the complete lag profile, even when zero is not best.

Keep the conversion of relative heading to a statistical forecast and the weighting fixed across groups. Report paired cluster intervals for the improvement against stack, the past direction control, and the shifted average in test and reserve separately. This analysis is secondary. It will not establish a daily biological clock. Time of day may stand in for light, human schedules, or predictable use of habitat. The comparison with shifted times is affected by variation in sampling availability.

## Outcome

Fit the development residual with **0.1815** times the short difference plus **0.1718** times the wide difference. Apply the same weights in both held-out groups. The direct past-heading control used coefficients 0.0983 and 0.1084. Mean loss reductions below include 95% cluster bootstrap intervals.

| Comparison | Test, 24 clusters | Reserve, 23 clusters |
|---|---:|---:|
| Versus no daily term | 0.01658 [0.00825, 0.02710] | 0.00792 [0.00308, 0.01335] |
| Versus direct past headings | 0.00426 [−0.00034, 0.00948] | 0.00195 [−0.00136, 0.00558] |
| Versus shifted daily predictions | 0.02577 [0.01430, 0.04017] | 0.01420 [0.00809, 0.02135] |

The daily term helps against the model without it on 22/24 and 17/23 clusters. The peak at zero is almost tied with the previous sampling interval. **The effect of daily timing is clearer than the advantage of our particular equation over reusing earlier headings.** The two held-out groups contribute 366,289 and 575,577 hourly forecasts. Overlapping days are not independent observations. See the [test](results/test_daily_stats.csv) and [reserve](results/reserve_daily_stats.csv) tables and the corresponding per-track CSVs with pair coverage.

![Effect of shifting the comparison with previous days](figures/clock.png)

```sh
python fetch.py dev test reserve
python daily.py
python plot_results.py daily
```

The [timing protocol](https://github.com/Krishiv-Thakuria/wonder/blob/06d7a73628584b0d68c41bcdf0d83c4cb9b8b861/discover-a-previously-unknown-mathematical-law-that-predicts/CLOCK.md) preceded holdout scoring. These fits use the two differences as corrections to the clipped stack. They are separate from the original joint linear fits called `diel` and `all`, which allow either member of a pair to be missing and use the full cadence range.
