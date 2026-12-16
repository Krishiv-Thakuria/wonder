# Both predicted dips appeared in the reserved CM Draconis visit

I published the [orbit, dates and decision rule](https://github.com/Krishiv-Thakuria/wonder/blob/04f898b725f1dad7ae17e217b8854ad124d0023e/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMORBIT.md) and the [test program](https://github.com/Krishiv-Thakuria/wonder/blob/04f898b725f1dad7ae17e217b8854ad124d0023e/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/cmreserve.py) before retrieving sector 56. I also waited for the [overlapping fast-cadence forecasts](https://github.com/Krishiv-Thakuria/wonder/blob/36856c1af993e37060063374507d4373bb57df8f/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/EMBERBRIGHT.md) to be frozen.

![Predictions and raw measurements in TESS sector 56](cmproof.png)

The predicted pair ranks first among **17 usable dates** at the same stellar phases. Both dips are shallower on average than the model. They still improve the fit at the published times, depths and widths. I did not move either dip or rescale the model. The lines through the points are ten-minute means. The upward triangle in the later window marks an off-scale exposure following the dip.

| Predicted midpoint in BTJD | In-window exposures | Predicted mean loss | Raw measured loss | Corrected measured loss |
|---|---:|---:|---:|---:|
| 2849.2550 | 21 | 1,554 ppm | 1,275 ppm | 1,294 ppm |
| 2849.6147 | 26 | 1,591 ppm | 1,010 ppm | 1,054 ppm |

The peaks were forecast 8 hours 38 minutes apart in the [original table](cmforecast.csv), using the forward solution fitted to raw photometry, cycle 19. Means in this table use only exposure centers at which the integrated prediction exceeds 800 ppm. Each depth is relative to a local line fitted outside the event with points available on both sides. The raw and corrected measurements share photons.

The preselected score sums the robust improvement over a local straight line for the two dips, then uses the weaker of the two reductions. It is **+27.75**. The best of the 16 comparison schedules is −34.01. All four channel and window combinations pass the sign and improvement requirements. [Comparison results](cmreserve.csv) · [Individual points](cmreserve_flux.csv)

## How much does this change the case?

This adds one genuinely withheld pair of measurements from a different visit to the same system and telescope. The ranking by itself has limited resolution, with just 17 comparison opportunities including the primary prediction. The [earlier test](CMTEST.md) used a simpler path. That path and the physical solutions are related. Do not multiply their tail estimates. A repeating signal still requires a source and a physical interpretation. The [sector 26 discrepancy](CMLONG.md), the sensitivity to sector 16, and possible stellar activity remain open.

## Verify

    python cmproof.py

This checks both mean depths, both predicted times and the ranking from the shared tables and produces the figure. For a direct rerun from [the 18,094 usable two-minute measurements](https://stpubdata.s3.amazonaws.com/tess/public/tid/s0056/0000/0001/9957/4208/tess2022244194134-s0056-0000000199574208-0243-s_lc.fits) run the following.

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmreserve.py
    python cmproof.py

NASA TESS via MAST. SHA-256 of the original file is df2a6093e5b46aba4714c9b3916b26cd43e5fa42f8dc2a864d33532c12534e9e. BTJD is BJD on the TDB scale minus 2,457,000 days.
