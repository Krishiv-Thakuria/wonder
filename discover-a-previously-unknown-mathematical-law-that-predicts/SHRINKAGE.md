# Can an explicit one-day rule beat a flexible forecast?

The strong comparator sometimes fails to beat a zero vector a day ahead. A simpler predictor can shrink the average past direction toward zero. This is a follow-up on the existing sites, with one new deposit of dabbling ducks. Before scoring it, exclude mallards and Eurasian wigeon because those taxa are represented in MoveBench. The source shares a research group with MoveBench, so this is a taxon-level check. Use the original 0.8–1.2 hour and 24-hour separation criteria for the benchmark and carnivore groups. For the duck study allow nominal intervals from 0.8 to 2.2 hours because the capture protocol can also operate every two hours. Also report the original interval subset.

For the seven days before issue, collect the n nonzero past headings at the same time of day as the forecast target. Call their sum S. Exclude any pair outside the timing tolerance. An exchangeable model with unit headings, pairwise dot-product expectation ρ and the same correlation with the future target gives expected squared loss for prediction a S of

    1 − 2 a n ρ + a² n (1 + (n−1)ρ).

For positive ρ the minimizing prediction is S divided by n + κ, with κ = (1−ρ)/ρ. This is an elementary shrinkage identity under assumptions, not a new biological law. Its adequacy for real animals is testable.

Estimate one common ρ in development from the mean dot products between targets and matched headings, averaging within tracks, tables and clusters. Also estimate ρ from the prefix of each individual, using displacements with the same phase at lags one to seven days, constrained to [0,1]. Use a common-rate fallback for fewer than 20 observed pairs. Compare the two estimators to zero, the unshrunk mean direction vector and a shifted time control. Evaluate a third alternative in which the individual estimate receives 50 pairs of prior weight at the common rate. Compare to the earlier boosted estimates only on identical rows. No coefficient will be fitted to duck outcomes.

The prediction is zero when no earlier headings are available. These are displacements starting at least one nominal day before issue, predicting a step one day after issue. Missing pairs never borrow the next observation after issue. The shifted control uses the same rule at offsets ±6 hours averaged in loss. Separate the evidence for daily recurrence from performance due to persistent routes regardless of clock time.

## What happened

The [specification](https://github.com/Krishiv-Thakuria/wonder/commit/e0ad146) preceded the duck evaluation. Development yielded ρ = 0.0624031. The fixed value worked poorly for carnivores. Combining it with each track's calibration estimate beat the unshrunk average in all four sources. Evidence against a directionless forecast was much weaker.

| Source | Forecasts | Common vs zero | Partly pooled vs zero [95% interval] | Partly pooled vs shifted |
|---|---:|---:|---:|---:|
| [Test](results/test_shrinkage_stats.csv) | 277,547 | +0.01130 | +0.01371 [0.00357, 0.02562] | +0.02784 |
| [Reserve](results/reserve_shrinkage_stats.csv) | 473,612 | +0.00245 | +0.00385 [0.00008, 0.00808] | +0.01519 |
| [Carnivores](results/carnivores_shrinkage_stats.csv) | 227,174 | −0.00474 | +0.00075 [−0.00194, 0.00399] | +0.00368 |
| [Ducks](results/ducks_shrinkage_stats.csv) | 60,569 | +0.00745 | +0.00624 [0.00353, 0.00896] | +0.02653 |
| Ducks, hourly subset | 18,244 | −0.00181 | −0.00091 [−0.01061, 0.00559] | +0.00311 |

The 80 eligible duck tracks came from 13 species-by-study combinations across five species. Each species improved against zero with partial pooling, but five signs give only p = 0.0625 two-sided. The hourly restriction left just 23 tracks and three species. The two cadence groups differ in their composition. A paired change of sampling rate would be needed to isolate cadence. The time-shifted control also changes which pairs are available.

The boosted model with earlier headings beat partial pooling by 0.00527 in test. Its differences in reserve and carnivores were inconclusive. The past displacements here start one through seven days before issue, so their **endpoints** can be less than one day before issue. The target starts 24 hours after issue within the observation timing tolerance. Repeated positions contribute a zero target. The derivation assumes unit headings and equal pair correlations, an approximation violated when steps repeat, sites change or observations are missing.

Additional observations from [van Toor et al., dabbling duck tracking data](https://doi.org/10.5281/zenodo.16940654) (CC BY 4.0). We selected tracks, removed duplicate times, converted positions to directions and summarized forecast errors. The other sources are credited in [TOMORROW.md](TOMORROW.md) and [MIXTURE.md](MIXTURE.md).

Run from this folder with the base dependencies. The script reads the committed per-track boosted predictions' mean errors for the matched comparison. To regenerate those first, run the [one-day analysis](TOMORROW.md).

```sh
python fetch.py dev test reserve
python external_fetch.py carnivores
python daily_fetch.py
python shrinkage.py
```
