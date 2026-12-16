# A separate check from ground-based spectroscopy of CM Draconis

**No persuasive common motion at the proposed orbit.** The 233 pairs of published velocities span 1,801 days on 29 nights. They are sensitive to large velocity changes. Even a Jupiter-mass object at the proposed period would produce only about 63 m/s RMS in the main comparison, against measured scatter of about 1,068 m/s. The data cannot distinguish a small planet from zero mass.

[Morales et al. (2009), section 2.2](https://arxiv.org/pdf/0810.1541#page=5) describe the spectra from the Whipple Observatory in Arizona. The script downloads [Table 4](https://content.cld.iop.org/journals/0004-637X/691/2/1400/revision1/apj294891t4_mrt.txt) and verifies its checksum. It treats the listed times as heliocentric ephemeris dates in TT and approximates the correction to barycentric TDB using the position of the Sun and a fixed sky direction.

## A simple cancellation

A star moves toward us as its companion recedes. Their velocities relative to their common center of mass cancel in a mass-weighted mean. A third body pulls both stars at once, so that part of their motion should survive. I used the same masses as in the [eclipse calculation](CMTHREE.md). For the main fit I allowed for a small mass-ratio error by projecting out the difference of the velocities along with a constant. Every night had equal total weight. The two measured velocities have correlated errors and the difference also contains noise.

I projected the [17 trajectories](CMNEXT.md) backward to these dates and used the line-of-sight velocity of each to estimate reflex motion at one Jupiter mass. The sign is positive for recession of the binary. Halving the integration step changed the predicted velocities by at most 0.006 m/s for the reference path. These are massless trajectories rescaled to approximate the reflex velocity. Long extrapolation, imperfect phase, binary activity and instrumental offsets dominate numerical precision.

| Fit | Signed amplitude in one-Jupiter template units | Night jackknife error |
|---|---:|---:|
| Reference plane_sap6 | −3.07 | 2.08 |
| Fixed mass ratio | −2.92 | 1.90 |
| Equal weight per spectrum | −1.12 | 1.16 |
| Values weighted by errors with 0.7 km/s floor | −1.55 | 1.20 |
| Separate offsets after gaps over 100 days | −1.48 | 2.02 |
| Restrict to velocity separations over 40 km/s | −3.30 | 2.16 |

The fitted amplitude across the 17 paths with equal night weights ranges from −3.17 to +0.23. Negative values indicate a projection opposite to the expected reflex motion. The sign and sensitivity do not justify inferring a mass. This result and the eclipse test use different measurements but share the proposed orbital paths.

[Results](cmvelsummary.csv) · [Reference contributions by night in km/s](cmvelnight.csv) · [Source](cmvelocity.py)

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmvelocity.py
