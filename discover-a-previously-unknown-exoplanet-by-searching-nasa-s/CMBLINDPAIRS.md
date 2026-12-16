# Four dips recover the CM Draconis timing pattern

I took two pairs of local dips and asked what they implied about the times of crossings in other visits. The standout solution has a period of **27.93294 days**. The two visits that generated this period contributed zero weight to its score. In all ten other visits the predicted date scored first among dates at the same phases of the binary orbit. The predicted light loss was positive against each star in both versions of the light curve in all ten visits.

![Ranking orbits built from four dips, then comparing a winning orbit to all well-covered dates at the same binary phase](cmblind.png)

## What the four dips say

In TESS sector 52 the two apparent crossings were about 8 hours 20 minutes apart. In sector 78 they were 8 hours 40 minutes apart, with the stars in the opposite order. Under a circular approximation, each pair implies a speed of about 1.73 binary separations per day from the projected stellar positions. Speed alone gives periods of about 30 days. Requiring one orbit to connect both pairs with a whole number of cycles gave the winning 25-cycle solution. The timing of the four peaks came from the automatic search of [these full-frame light curves](CMFULL.md). No prior value for the candidate's period was supplied to the search.

| TESS sector | Star A, BTJD | Star B, BTJD | Speed, separations per day |
|---|---:|---:|---:|
| 52 | 2737.93504 | 2737.58782 | 1.7261 |
| 78 | 3435.87350 | 3436.23461 | 1.7271 |

For each of the [2,117 dimming proposals](cmblindpairs.csv), I excluded its own two source sectors and repeated the [two-star scoring procedure](DOUBLETS.md). Four proposals had inadequate coverage. The 11 highest scores among the rest belong to the same period family. Some even use disjoint sets of source visits, for example the first and fourth solutions. The highest score was 10.71. The strongest alternative outside 27.88 to 27.98 days scored 3.54. Repeating the entire experiment for brightenings gave a best score of 3.75. On just the eight visits from 2024, the best dimming scored 8.01 at 27.93096 days. Scores are useful for ordering hypotheses and are not standard deviations.

I moved each conjunction of the leading solution by whole binary periods within its visit. At least three usable samples per star were required. This gave 163 alternative dates across the ten visits. At each date I summed the weighted signal across stars and took the smaller of the raw and corrected scores. The predicted date always ranked first. Using the weakest of the four star and reduction scores, the date ranked first nine times and third in sector 82. [All dates](cmblinddates.csv) · [Ranks](cmblindrank.csv) · [Individual stellar crossings](cmblindevents.csv)

## What remains uncertain

The algorithm had no input period for this signal, but I already knew about [the candidate](CMGUIDE.md) when developing it. The ten comparison visits helped choose the winning proposal. Solutions share data and dates, and the raw and corrected measurements come from the same telescope. Multiplying ranks or sign rates together would exaggerate the evidence. This is a retrospective check on sectors 52, 57–59, 76, 78–79 and 82–86. It excludes the [troublesome sector 26](CM26.md) and does not explain it. The earlier [separate check in sector 56](CMRESERVE.md) remains the more informative prediction.

Use the existing full-frame working directory and [doublet.cpp](doublet.cpp). The winning scores are checked against an independent calculation that projects the edges of the stellar disks back to conjunction times at every sample.

    c++ -O3 -std=c++17 -fPIC -shared doublet.cpp -o doublet.so
    python cmblindpairs.py
    python cmblinddates.py
    python cmblindplot.py

[Pair exclusion](cmblindpairs.py) · [Matched dates](cmblinddates.py) · [Figure](cmblindplot.py)
