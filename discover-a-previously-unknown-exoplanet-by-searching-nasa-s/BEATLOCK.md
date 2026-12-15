# Kepler forecasts from the timing of known transits

[Search design](BEATS.md) · [Control comparison](BEATCONTROLS.md) · [Training file hashes](beatfiles_train.csv) · [All 1,822 peaks](beatpeaks.csv) · [456 forecasts](beatpred.csv) · [Training windows](beatwindows.csv.gz)

We observed 2,792,437 usable samples in 822 Kepler products. The list commits three dip predictions and three brightening predictions on each star, before accessing the reserved long-cadence files. All 21,251 contributing windows were checked for timing, direction, quarter and scoring. Epochs in the forecast file are unmodified reference times. For each integer cycle apply the listed mode and duration with the sine and phase in the search design.

| Group | Fields | Forecasts | Windows |
|---|---:|---:|---:|
| Search | 44 | 264 | 13,111 |
| Selected controls | 32 | 192 | 8,140 |

The SHA-256 of beatpred.csv is `a5d0d631c64cc4b6e7bde217226da939d80656a2a3df4673964716da71aea8d3`.

## Training leads

| KIC | Period (days) | Dim in both / total | Weaker score | Timing amplitude in durations |
|---|---:|---:|---:|---:|
| 5475431 | 1.82325 | 240/266 | 19.02 | 0 |
| 9662811 | 83.08950 | 6/6 | 5.89 | 1.5 |
| 8313667 | 40.57141 | 16/18 | 5.74 | 0 |
| 6779726 | 90.48993 | 9/9 | 5.61 | 1.5 |
| 4242147 | 14.98955 | 35/43 | 5.56 | 1.5 |

These are the highest-scoring first-ranked dimmings among the 44 targets. The leader is a [previously seen variation](SLOPE1546.md). The next four have scores comparable to the best brightenings. Among all first-ranked dips 20 favor the largest allowed timing shift, compared with 18 first-ranked brightenings. A preference for a timing shift alone provides little evidence.

The [pipeline comparison](beatcross.csv) projects each earlier Kepler threshold crossing across the mission and checks whether centers could overlap at the trial times. One of 132 search dips overlaps on at least half its cycles, on KIC 5475431. All 32 first-ranked control dips do. This uses the [638 archived crossings](beattce.csv) and does not exhaust prior publications.

## Brightness and apparent timing changes

Using training light curves, compare timing residuals against brightness gradients outside each expected transit. Work on [stellar surface structure and timing](https://arxiv.org/abs/1407.1979) motivates this check. Use a half-gap equal to the larger of 0.10 days and the timing mask half-width. Fit a line in the two adjacent intervals extending to 1.9 times that distance or 0.45 periods, whichever is closer. Require three points per side. Include catalog timings with no outlier, overlap or timing flag. There are [4,640 local measurements](clockwings.csv). Of 61 stars with at least 20 measurements spanning five quarters, 27 are controls.

For each quarter, learn timing as a linear function of brightness slope in all the other quarters. Compare squared prediction error with using the mean in those other quarters. [Seven stars](clockslopes.csv) improve in both reductions. KOI-1546 improves by 49% in both. The next best achieves 10% in the weaker reduction. Stellar contamination is a serious concern on this one field, with little evidence that this simple predictor generalizes to most of the sample. This diagnostic does not change the list.

## Reproduce

The first commands work offline.

    python beatlock.py
    python beattce.py
    python clockslopes.py --offline

The full commands require a clean checkout. Do this before bringing in test observations. The pipeline comparison uses the four published tables. Existing files in the checkout are the reference for catalog revisions.

    c++ -std=c++17 -O3 beatgrid.cpp -o beatgrid
    python beattime.py --fetch
    python beatfetch.py train
    python beatsweep.py
    python beatlock.py --export
    python beattce.py --fetch
    python beattce.py
    python clockslopes.py
