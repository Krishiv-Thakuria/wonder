# Strictly separated one-day forecasts

The delay scan revealed a peak around 24 intervals. This follow-up targets a displacement starting exactly 24 **hours** after the forecast is issued. It does not require a recorded step immediately after issue. The task therefore avoids both a common GPS fix and the immediate future availability screen used in the delay sweep.

We will use the 0.8–1.2 hour cadence range, original timing tolerance, three-step history, at least 30 forecast cases per qualifying animal and prefix-only statistics. Compare three nested heading-vector regressions with histogram gradient boosting:

1. Recent motion, fitted movement state, solar phase, multi-scale spatial centers, return term and unordered spatial history.
2. Add the mean directions of matched past displacements and how often pairs were available.
3. Add the two relative bearing differences from the timing experiment.

Train only on development data, choosing from 40, 100 and 200 trees by four-fold validation within development clusters. Report incremental skill from the past headings, the differences, and the combination on both previously used groups. Extend to the anonymized carnivore archive grouping tracks by taxon, with another summary excluding binomial names represented in MoveBench. Longitude shifts in the latter archive can affect bases and local solar phase. The comparison is exploratory, not a new blind dataset.

## What held up

Earlier headings from corresponding times improved the spatial predictor for both benchmark groups. The additional bearing differences gave little consistent gain. Most importantly, improvement over the more complicated baseline did not always mean a useful absolute forecast. In reserve the full model was essentially tied with a zero vector, the forecast for no preferred direction.

| Source | Earlier directions vs space | Further gain from differences | Full model vs zero |
|---|---:|---:|---:|
| Test, 277,547 cases | +0.01745 | +0.00051 | +0.01950 |
| Reserve, 473,612 cases | +0.01291 | +0.00085 | +0.00049 |
| Carnivores, 227,174 cases | +0.00209 | +0.00008 | +0.00175 |

The 95% cluster intervals for the full model against zero were [0.00986, 0.03041], [−0.01726, 0.01155] and [0.00078, 0.00269]. All three intervals for the additional differences included zero. For the seven binomial groups absent from the benchmark, the combined improvement over space was 0.00238 [−0.00047, 0.00551]. These checks argue for reporting the modest predictive value of recurring direction and against a special law based on the relative bearings. The [external data attribution](MIXTURE.md) and [nonlinear benchmark](NONLINEAR.md) also apply here.

```sh
python -m pip install -r flexible-requirements.txt
python fetch.py dev test reserve
python external_fetch.py carnivores
python tomorrow.py
```

[Development](results/tomorrow_cv.csv) · [Test](results/test_tomorrow_stats.csv) · [Reserve](results/reserve_tomorrow_stats.csv) · [Carnivores](results/carnivores_tomorrow_stats.csv) · [Other binomials](results/other_taxa_tomorrow_stats.csv)
