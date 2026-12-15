# How long should another planet take to cross its star?

I selected [30 more TESS systems](planestars.csv) with at least two reported small planets or candidates. I reserved 265 sectors and used only the other 525 for search and calibration. The [63 catalog signals](planeknown.csv) include planet candidates that could be false positives. None of these signals would count as new.

## Three ways to estimate a duration

For each catalog entry, hide its duration. Use the estimated stellar parameters, the period and the reported planet size. Assume a circular orbit. For size ratio r, orbital radius a in stellar radii and q = |cos i|, the first-to-last contact duration is

    D = (P/π) asin sqrt(((1+r)² − (a q)²) / (a² (1−q²)))

If the numerator inside the root is negative, the model predicts no transit. Try q = 0, then try the median q inferred from the remaining signals on the star. Also predict D using the other transits' median D / [(1+r) P^(1/3)]. This scaling tracks the speed of a circular orbit. For background on duration ratios, see [Fabrycky et al.](https://arxiv.org/abs/1202.6328).

| Estimate | Median absolute fractional error | Within 25% of measured duration |
|---|---:|---:|
| Through the center | 16.8% | 42/63 |
| Shared inclination | 37.0% | 27/63 |
| Scale the other durations | 21.9% | 36/63 |

A common inclination predicts **no crossing for 15 reported signals**. Errors in stellar parameters, different inclinations, eccentricity and poor catalog fits all matter. The duration alternatives are approximate. I chose three fractions of the central duration after looking at the catalog, 0.40, 0.65 and 0.96. At least one falls within 25% on 61/63. On the actual search grid, using a common assumed radius ratio of 0.018 and rounding to 12 widths between 0.021 and 0.49 days, 56/60 in-range signals have an option within 25%. This measures coverage of possible durations. It says nothing about how many planets can be detected.

## Two calibration examples

For each star select the strongest expected in-range signal using catalog radius squared times the square root of duration divided by period. Omit its mask and period exclusion. Search the training sectors again without specifying the signal's period or phase. For the first two processed stars the strongest dips line up with known events at an incorrect period.

| Catalog label | Catalog period | Best trial | Windows coincident within half a catalog duration | Median depth on coincident / other windows |
|---|---:|---:|---:|---:|
| [TOI-213.01](https://science.nasa.gov/exoplanet-catalog/toi-213-b/) | 23.51992 d | 11.76018 d | 5/11 | 1,066 / 141 ppm |
| TOI-2103.02 | 20.29265 d | 40.58382 d | 7/7 | 470 / no other windows |

These figures use the corrected light curve with a quadratic baseline. TOI-213 has just five coincident events on this trial, while the search requires six usable events. The extra windows at half the period add weaker fluctuations. The trial on TOI-2103 picks out alternate events. I will keep exact period recoveries separate from these aliases. See [pilot predictions](planepilot.csv) and [individual windows](planepilotevents.csv).

## Search and test rules

* The [selection](planesample.py) starts from the [earlier eligibility cuts](choose109.py) using TESS two-minute files in sectors 1–109, [ExoFOP](https://exofop.ipac.caltech.edu/tess/) notices and the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/). It excludes the earlier 60 targets, previous TESS host and quiet-star lists, both K2 comparisons and targets in the CHEOPS lists specified in the code. Each field has at least ten sectors. Reserve the second, fifth, eighth and so on. None of the reserved two-minute files were present in the project cache at selection. This is a within-mission check.
* Mask reported transit windows, skip trial periods within 0.2% of catalog periods and search 0.55–45 days with at least six usable events. Times use BTJD. Fit a trapezoid with 18% ingress and egress on a local quadratic trend in corrected and raw data. Fit again with a line. Use the native two-minute samples with explicit coverage checks. The center grid is ten minutes. Standardize each depth times the square root of template information within each sector and width, clipping to ±4.5. Rank by the sum of the average quadratic scores divided by the square root of count. Retain six separated periods per sign. The linear fit provides a subsequent check.
* Freeze the resulting 360 predictions before reading the reserved light curves. Compute each held score as its signed standardized sum divided by the square root of event count. Require four usable events, three positive in both quadratic reductions across at least two sectors, weaker quadratic score ≥3.5, both linear scores ≥2 and both quadratic scores ≥2 after dropping any sector.
* For each field generate 16,384 random phase offsets per sector. Apply a shared fraction of a cycle to both signs, all predictions and all systems with that sector. Keep the largest weaker quadratic score across all twelve predictions per field. Require 30 × (1 + number of field maxima at least as high) / 16,385 ≤ 0.05. This accounts for the 30 fields under the phase-shift comparison. Real systematic signals and inaccurate masks can still pass. A surviving signal needs source, novelty and astrophysical checks.

SHA-256 of planestars.csv

    9f1155308c38b86b7912eb8829dba22fa465a06971ad119668f6a95eae482844

## Reproduce

Run offline from this folder with the README dependencies and a C++17 compiler.

    python planeprior.py
    python planescan.py --check
    python planematch.py --pilot
    c++ -O3 -std=c++17 planeshape.cpp -o planeshape
    c++ -O3 -std=c++17 phase109.cpp -o phase109
    python planetest.py

The tests compare against dense least squares at irregular times and direct enumeration of both period folds and shifted event indices. To reproduce the pilot from the archive using only the first two targets in an otherwise clean checkout, run

    python -c 'import planesample as p; rows=p.fields()[:2]; p.fields=lambda: rows; p.get("train")'
    python planescan.py
    python planeeval.py --controls
    python planematch.py

For the full training sample, replace the first command with `python planesample.py train`. To refresh the field selection instead of using the fixed input tables, run catalogs.py, files109.py, planesample.py --select and planeprior.py --select in that order in another copy. The public catalogs and their fitted periods change.
