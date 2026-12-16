# Does the timing of the two stars explain the sector 26 failure?

**No.** I measured 594 primary and secondary eclipses of CM Draconis. They imply changes of seconds to the binary clock. After propagating those changes through the candidate calculation, none of the twelve [predictions made without sector 26](CMQUIET.md) succeeds there. The biggest shift of a sampled dip center in that visit is 26.4 seconds, much smaller than the [exploratory 44 to 45 minute delay](CMOFFSET.md).

## Timing the stellar eclipses

For each of 25 TESS sectors I used complete two-minute measurements around the two deep eclipses each cycle. I fitted a line outside the stellar eclipse and reflected the two sides about a common center. A robust fit minimizes the differences between symmetric times 4 to 36 minutes from that center. I repeated this on the corrected light and on a narrower range of the eclipse wings. Starspots, flares, asymmetry and propagation delay can bias this estimator.

The reference model takes its kinematic parameters from the [previous orbital calculation](CMORBIT.md), with a primary epoch of BTJD 1738.66065 and a period of 1.268390011 days. It puts the secondary eclipse 128.53 seconds before the half-cycle mark.

| Eclipse | Number | Median delay across sectors | Range of sector medians | Sector 26 |
|---|---:|---:|---:|---:|
| Primary | 293 | 12.94 s | 6.85–14.80 s | 11.80 s |
| Secondary | 301 | 21.32 s | 19.80–22.54 s | 20.65 s |

Changing the brightness reduction moves the sector medians by less than 0.7 seconds. Changing the wing range moves them by up to 1.31 seconds. This is a sensitivity test. It does not measure the absolute accuracy of the eclipse model to that precision.

## What changes in the transit predictions?

I changed the primary epoch and solved for the eccentricity component e cos ω that matches the secondary delay with e sin ω held fixed. The overall median delays would shift e cos ω from −0.001842 to −0.001722. This absorbs possible effects other than eccentricity. The other stellar parameters, each projected planet's initial position, velocity and size, and the observed samples remain fixed.

* **Sector corrections.** Change the projected stellar positions separately in each visit, while holding the acceleration model fixed. The largest displacement of the light-loss-weighted center among the observed sector 26 blocks is 17.2 seconds.
* **Common correction.** Use the median delays to change the stellar positions and the gravitational forces for the whole integration. The largest such displacement in sector 26 is 26.4 seconds and across all complete-data solutions is 33.8 seconds.

The code first reproduces all 24 relevant recorded gains under the original assumptions. Below, a negative range means that adding the predicted transit makes the fit worse for every tested path. The twelve paths share measurements.

| Clock | Gain range on sector 26 excluded from training |
|---|---:|
| Original | −44.89 to −34.97 |
| Sector corrections | −44.53 to −35.14 |
| Common correction | −45.07 to −36.12 |

This test only varies the measured stellar timing. It leaves open additional bodies, a different planetary trajectory, nonuniform stellar surfaces or a spurious planetary interpretation.

[Individual eclipses](cmstellar.csv) · [Sector medians](cmstellarsectors.csv) · [All sensitivity tests](cmretime.csv)

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmstellar.py
    python cmretime.py
