# A common time shift helps explain the two sector 26 discrepancies

I kept the two stars on their orbits and delayed the proposed object along its path. This changes the time, duration and even existence of each crossing. I varied the delay between −120 and +120 minutes. The [original forward orbit](CMORBIT.md) is still wrong in [sector 26](CMLONG.md). The best compromise at the original speed is **44 to 45 minutes late** across four reductions.

![Timing profiles for CM Draconis](cmoffset.png)

## Can we predict one discrepancy from another?

Only partly. The results depend on how I accounted for stellar variation. A straight line fitted to the raw light in each window gives individually preferred delays of +44 and +42 minutes. Applying the first window’s offset to the other improves the second window by +6.1. The reverse gives +22.3. But when I also remove the median profile of the neighboring binary cycles, the first window on its own prefers the negative edge of the grid. Using that delay on the other window gives −36.8. A flare and the grazing geometry make the first window particularly fragile.

An extrapolation from the best separate offsets in sectors 24 and 25 gives a delay of 50 to 54 minutes one revolution later. At the upper end the first event almost vanishes. This is a retrospective check. I already knew these light curves, and a linear trend need not represent physical motion.

| Measurements | Delay from trend | Combined gain at trend | Best shared delay | First gain there | Second gain there |
|---|---:|---:|---:|---:|---:|
| Aperture | +54 | 5.1 | +44 | 25.1 | 6.1 |
| Aperture with neighbors | +52 | 22.0 | +44 | 28.4 | 17.2 |
| Corrected | +52 | 12.7 | +44 | 17.1 | 10.0 |
| Corrected with neighbors | +50 | 36.6 | +45 | 24.1 | 23.5 |

All delays are minutes. Gains compare a robust line plus the template with a robust line alone, fitted separately. Larger values favor the template. All four reductions use the same underlying exposures. No significance or additional body can be inferred from this exercise. [Timing fits](cmoffset.csv) · [Plot data](cmoffset_curve.csv) · [Example measurements relative to line alone](cmoffset_points.csv)

## Wider diagnostic

I also tested clock rates of 80% through 120% in 1% steps with a three-minute delay grid. I changed only the planet’s time coordinate relative to the instant its projected x coordinate passes zero. The interpolation uses a minute grid from the full binary calculation. The [results across visits](cmpace.csv) include the fixed path, a free delay, free speed and both free. In sector 26, the best speed change alone still worsens one of the two windows in the raw aperture series. The freedom also fails to recover both sector 15 windows together. For early visits the [full grids](cmpace_maps.csv) show the combined gain with the six-cycle correction. Each visit has separate nuisance trends. These free parameters are diagnostic and do not constitute a connected trajectory.

## Reproduce

    python cmoffsetplot.py

To rebuild from NASA TESS photometry, include the [reserved visit](CMRESERVE.md) and [early files](CMLONG.md).

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmdra.py search
    python cmdra.py test
    python cmextra.py 15
    python cmextra.py 86
    python cmreserve.py
    python cmpace.py
    python cmoffset.py
    python cmoffsetplot.py
