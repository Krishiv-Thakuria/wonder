# Forecasts after removing strong stellar signals

I reran the search on the same 668 recent light curves, following the [four-star pilot](LATECLEAN.md). The filter fitted oscillations on 283 light curves and masked 9,848 samples near rapid brightenings. It greatly reduced the number of strong peaks in both directions.

| Search statistic | Original | After filtering |
|---|---:|---:|
| Strong dip forecasts with merit ≥7 | 35 | 4 |
| Strong brightening forecasts with merit ≥7 | 50 | 7 |
| Full-depth simulated transits recovered in the ten best periods | 47/48 | 48/48 |
| Half-depth simulated transits recovered in the ten best periods | 39/48 | 43/48 |
| Half-depth simulations ranked first | 33/48 | 33/48 |

All four remaining high-scoring dips come from the same [variable star](HALVES.md). One quieter field, TIC 32556882, has 12 positive windows at a period of 8.675 days in both searches. Its data were unchanged by this filter. Both analyses use the same measurements. Agreement here provides no independent confirmation.

All four additional half-depth recoveries were in positions two through eight. Two of those gains are on stars already examined in the pilot. The difference in recovery rate is exploratory. Recovery only requires approximate phase and period within the top ten, so these counts do not give the probability of passing the entire forecast test.

### Frozen comparison

There are 772 periods in each direction. Of these, 648 dips and 690 brightenings meet the two training thresholds. Keep all 1,544 in the correction for testing multiple predictions. Use the same older observations with the new filter and the [original testing protocol](SMALLSTARS.md), multiplying the corrected tail estimate by two for the two methods. Original tests were in progress by the time this second method was designed. The later comparison is secondary and shares observations with the first.

[Predictions](again_train.csv) · [Filters](again_train_log.csv) · [Injection runs](again_control.csv) · [Original simulations](latecontrol.csv)

Run `python againaudit.py` offline for a check against 54,013 individual event windows, including sector membership, timing, positive counts and scores. This uses both compressed event files. The script checks injection metadata and recounts reported recoveries. The complete period search and injection reruns are in [the pilot instructions](LATECLEAN.md).
