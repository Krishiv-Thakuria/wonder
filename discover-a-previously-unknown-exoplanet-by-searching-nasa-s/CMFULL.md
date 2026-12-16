# A separate extraction of CM Draconis from full-frame images

I retrieved the [MIT Quick-Look Pipeline](https://archive.stsci.edu/hlsp/qlp) measurements at **17 visits**. I tested the [forward orbit](CMORBIT.md) with no changes to its timing, size or orientation. The 26 short windows generally agree with the other reduction. The longer problem in sector 26 persists. The telescope exposures overlap. This checks extraction sensitivity and cannot count as additional transits.

## Calibrating the relative depth

The large eclipses of the two stars provide a built-in comparison. I formed a median profile for each type of stellar eclipse from the TESS two-minute corrected light curves. I averaged that profile across the full-frame exposures of 30 minutes, 10 minutes or 200 seconds, then fitted a scale factor and an intercept to the large eclipses in each visit. I applied the measured scale to the predicted small dips. This assumes their light comes from the binary. The raw scales vary from 0.57 to 0.89, so ignoring the scale could overstate discrepancies.

## Results

I used a straight line per window with and without subtraction of the median of nearby binary cycles. The paired checks below are on the raw QLP aperture series. The processed QLP series gives similar results.

| Test | Line only | After comparison with nearby cycles |
|---|---:|---:|
| Short crossings with a positive fitted depth | 26/26 | 26/26 |
| Short crossings where the fixed trajectory improves the score | 25/26 | 26/26 |
| Median fitted amplitude as a multiple of the prediction | 0.96 | 1.06 |

The one negative score difference in the line-only comparison is the earlier dip in sector 86. The fitted depth there is only 49% of the predicted one. A positive fitted amplitude alone is weak evidence, particularly in the sparsely sampled early visits.

The later portions of sectors 24 and 25 again favor the forward model. The first window of sector 15 and the long sector 26 prediction are still poor in both products, with or without correction. The later sector 26 event has only one full-frame exposure above 800 ppm predicted depth and the result depends on the baseline. The [two-minute analysis](CMLONG.md) remains more informative there.

[Input files and hashes](cmfull.csv) · [Comparisons](cmcompare.csv) · [Full-frame data near predictions](cmcompare_points.csv)

## Reproduce

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmdra.py search
    python cmdra.py test
    python cmextra.py 86
    python cmfull.py
    python cmcompare.py

The first two-minute inputs are needed for the stellar eclipse calibration. For sectors 76, 78 and 79 the full-frame products are version 2. Other visits use version 1. Based on NASA TESS data at MAST.
