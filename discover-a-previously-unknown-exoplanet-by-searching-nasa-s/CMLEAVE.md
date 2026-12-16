# The flexible orbit fails to predict whole seasons

The [joint fits](CMJOINT.md) can accommodate the sector 26 measurements when those measurements are included. But leaving out that visit reverses the result. Worse, when I fit the object without the first or last group of TESS visits, all four reductions favor the local brightness trends alone over the extrapolated trajectory for the omitted group.

| Measurement | Positive single visits out of 17 | Sector 26 | Sector 56 | Earliest group | Latest group |
|---|---:|---:|---:|---:|---:|
| Aperture with neighboring cycles | 16 | −47.4 | +32.9 | −149.8 | −600.2 |
| Corrected with neighboring cycles | 16 | −48.5 | +25.4 | −186.3 | −501.1 |
| Aperture | 15 | −45.4 | +13.4 | −163.7 | −556.8 |
| Corrected | 14 | −53.2 | +12.7 | −197.3 | −503.9 |

The last four columns are changes in robust fit score across the omitted measurements. Positive favors the prediction. Large negative values mean the prediction made matters worse. The earliest group consists of sectors 16, 24, 25 and 26. The latest includes 76, 78, 79 and 82 to 86. Sectors without two-minute measurements in the selected windows do not enter these tests.

## Why the original test can pass while these fail

The [initial test](CMTEST.md) used a bank of simple projected tracks and a dimming statistic. Here a physical orbit predicts the times, widths and depths, and a confidently misplaced prediction incurs a penalty. A series of small changes in the starting state can accumulate over dozens of orbits. Both the data and the assumptions need further scrutiny.

I tried three period seeds starting near the original short-pair solution. I selected the best on the retained windows alone and integrated its prediction across exposures in each omitted window with seven samples. The local line still fits each omitted window under each hypothesis. The starting solution and the choice of windows used the full campaign, so this is a stability check after selection. The [earlier reserved visit](CMRESERVE.md) remains a separate experiment.

## Reproduce

    python cmleavecheck.py

To rerun the fits after retrieving the files and compiling the library as in [the joint analysis](CMJOINT.md), run the following.

    for k in sap pdc; do for w in 6 0; do python cmjointleave.py "$k" "$w"; done; done
    python cmleavecheck.py

Files beginning with cmleaveparts record the score changes for each window. The remaining four tables give the initial state, radius and total gains for every omission. Files ending in 6 use neighboring stellar cycles. Those ending in 0 use a local line alone.
