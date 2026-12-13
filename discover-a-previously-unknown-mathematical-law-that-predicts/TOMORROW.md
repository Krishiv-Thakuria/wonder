# Strictly separated one-day forecasts

The delay scan revealed a peak around 24 intervals. This follow-up targets a displacement starting exactly 24 **hours** after the forecast is issued. It does not require a recorded step immediately after issue. The task therefore avoids both a common GPS fix and the immediate future availability screen used in the delay sweep.

We will use the 0.8–1.2 hour cadence range, original timing tolerance, three-step history, at least 30 forecast cases per qualifying animal and prefix-only statistics. Compare three nested heading-vector regressions with histogram gradient boosting:

1. Recent motion, fitted movement state, solar phase, multi-scale spatial centers, return term and unordered spatial history.
2. Add the mean directions of matched past displacements and how often pairs were available.
3. Add the two relative bearing differences from the timing experiment.

Train only on development data, choosing from 40, 100 and 200 trees by four-fold validation within development clusters. Report incremental skill from the past headings, the differences, and the combination on both previously used groups. Extend to the anonymized carnivore archive grouping tracks by taxon, with another summary excluding binomial names represented in MoveBench. Longitude shifts in the latter archive can affect bases and local solar phase. The comparison is exploratory, not a new blind dataset.
