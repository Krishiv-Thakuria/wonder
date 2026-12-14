# Longer-period follow-up

I looked for isolated events in the first 240 stars of the [low-noise sample](SWEEP.md) before matching them to any orbit. The search averages two-minute observations into twenty-minute bins and compares 2–12 hour windows to equal flanking windows. Each score uses the median absolute deviation of all such local measurements in that sector. Both dimmings and brightenings go through the same cuts for coverage, change across the baseline, asymmetry and raw-flux agreement.

Pair spacings span 32 to 160 days. A third event must occur close to one further spacing. The ranking caps the influence of one strong outlier and of features weak in raw aperture flux. These are exploratory scores. With this cadence, many putative pairs cannot be checked for a third event.

| First 240 stars | Dips | Brightenings |
|---|---:|---:|
| All pairs, including those with a third match | 4,038 | 3,775 |
| Triples | 15 | 11 |

The top dim triple is TIC 365775164 at about 38.25 days. Other stars have six, fourteen and fifteen similar-sign excursions close to those respective times. Two of the strongest isolated dips near BTJD 4038.413 on different stars agree within a minute. Coincidences can arise by chance in this many light curves and shared instrumental noise is a concern. No convincing new object emerges from these counts.

[Triples with coincidence counts](triples240.csv) · [Highest-ranked isolated events of both signs](isolated240.csv)

```sh
python sweep.py batch.tsv 240
python singles.py batch.tsv 0 240
python spaced.py batch.tsv 0 240
python shared.py batch.tsv 0 240
```

## Rows 241–480

The other 240 stars contribute 3,875 dimming pairs and 4,129 brightening pairs, including twelve dimming triples and nine brightening triples. Together the two searches give 27 versus 20 triples. The highest-ranked dip triple here is TIC 139328314 with 38.51 days between events. Same-sign counts at those times are 4, 7 and 17. TIC 121714456 has fewer coincident features (1, 1 and 0) around three dips at 35.80 days. Its three individual scores are only 3.33, 3.54 and 3.71, and the available sector 32 QLP request returned no product. Neither clears the trial count.

[Triple timing and coincidences](triples480.csv) · [Strongest isolated events](isolated480.csv)

Repeat the commands above with sweep limit 480 and interval 240 480.
