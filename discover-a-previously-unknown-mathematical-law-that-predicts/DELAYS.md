# A near-term prediction and a daily recurrence

The main gap test failed. To check whether transporting a one-step equation to a different horizon caused the failure, I re-estimated the coefficients on development tracks for each delay from 0 through 48 nominal steps. For delay h, predict the direction from t+h to t+h+1 using only information through t. The population is restricted to the primary forecast origins where both target fixes are available at the requested cadence. Each track must contribute 30 cases at that delay. The one-step hidden-state forecast stays in the feature set, with a new fitted coefficient at each horizon. At delay zero the code verifies agreement with the frozen models.

![Out-of-study forecasts as a function of delay](figures/delays.png)

A delay of one interval **removes the clear incremental return effect**, even after re-estimation. Gains over the strong model were −0.00015 [−0.00252, 0.00181] and +0.00077 [−0.00091, 0.00255]. This makes the negative result more informative than simply carrying one-step coefficients forward.

The daily features behave differently. Added to the model already using the return term, they improved error at delay one by 0.00907 and 0.00346. With 24 intervals of separation, the gains reappeared at 0.01090 [0.00399, 0.01943] and 0.00326 [0.00125, 0.00571]. Many, though not all, tracks are hourly. Coverage changes with delay, and the displayed bands are **pointwise**. The scan is exploratory. See the [test](results/test_horizon_stats.csv) and [reserve](results/reserve_horizon_stats.csv) curves.

## Which endpoint matters?

For each interval multiple S, hold the predictions and eligible cases fixed. Score the bearings from the last observed position at 0 to S, from 1 to S, from 0 to S+1, and from 1 to S+1. All four fixes must be observed within 20% of one native interval of their nominal times. At S=4, advancing just the **start** gave return-term gains of −0.00907 and −0.01422, whereas advancing just the **end** gave +0.03023 and +0.01981. At S=8 these changes were −0.00391 and −0.00580 versus +0.01389 and +0.02059. Across the six intervals tested, averaging gains at the two endpoints separately favors the forecasts that share a position with the inputs. In [test](results/test_endpoint_stats.csv) and [reserve](results/reserve_endpoint_stats.csv), the negative `penalty_near` vs `penalty_far` contrast means the term helps less when the target starts later.

The end-shift and start-shift steps differ in duration. These checks do not uniquely diagnose sensor error. A turn linked to the animal's current location, regression toward a bounded habitat or the geometry of a shared noisy point can all do this. Four external deposits supply additional descriptive rows. Intervals from a single deposit have no between-study uncertainty estimate.

```sh
python fetch.py dev test reserve
python horizons.py
python plot_delays.py
python endpoints.py test reserve
python -m pip install -r external-requirements.txt
python external_fetch.py cattle gulls raptors buffalo
python endpoints.py cattle gulls raptors buffalo
```
