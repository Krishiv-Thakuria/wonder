# Do the two terms still help a flexible model?

For each origin rotate the axes to the latest nonzero heading in the three-step history, defaulting to east. Train two histogram gradient-boosting regressors to predict longitudinal and transverse components independently. Inputs include relative step lengths, track scale and persistence, past turning geometry, solar phase at the observed position, cadence, filtered switching forecast and positions relative to the prefix center and trailing 8, 32 and 128 interval centers. These models use no taxon or study labels as features.

We compared four nested feature sets. Four-fold grouped cross-validation on development data selected 100 boosting iterations for all four variants from 40, 100 and 200. The learning rate is 0.06, with 15 leaves per tree and a minimum leaf size of 250. Train and evaluate on the same weighted populations as the main test and clip predictions into the unit disk. These are secondary benchmarks, outside the two main hypothesis tests.

| Added inputs | Test reduction [95% interval] | Reserve reduction [95% interval] |
|---|---:|---:|
| Return vector | 0.01439 [0.00843, 0.02078] | 0.01459 [0.01000, 0.01923] |
| Two daily differences as well | 0.01404 [0.00824, 0.02126] | 0.00701 [0.00283, 0.01144] |
| All eight bearings and their ranges as well | 0.00049 [−0.00037, 0.00133] | 0.00126 [0.00027, 0.00238] |

The return term helped 23/25 test and 25/27 reserve clusters. The daily terms helped 23/25 and 20/27. Extra raw lags supplied smaller gains. This supports compressing a long movement history into a few inputs. It does not establish that this compression is optimal, or that an animal uses these calculations. The fully featured tree model beat the full linear model by 0.00238 and 0.00382 on average.

See the [development scores](results/nonlinear_cv.csv), [test](results/test_flexible_comparisons.csv) and [reserve](results/reserve_flexible_comparisons.csv) contrasts. The daily features here follow the joint linear models. The separately [matched timing test](CLOCK.md) requires both endpoints of a daily pair.

```sh
python -m pip install -r flexible-requirements.txt
python fetch.py dev test reserve
python flexible.py
```

This command joins predictions to the published main-test CSVs. To regenerate those first run the main evaluations in the README.
