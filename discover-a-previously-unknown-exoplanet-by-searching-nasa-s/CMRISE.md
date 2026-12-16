# Looking for a dip while the two stars uncover one another

The [sector 26 failure](CM26.md) is a reason to look at this visit particularly closely. At the primary eclipse centered near BTJD 2011.364502 the stars hide a large fraction of one another. The planetary trajectory fits masked these times. The [previous margin check](CMWING.md) scored only minutes +43 to +56. This test ends earlier, using two-minute exposure centers from −67 through +42.98. Some earlier baseline data overlap. This is a retrospective test on known observations.

All five projected paths cross the exposed part of star 1 as the stellar eclipse ends. The planet would be more than 1.5 radii of star 2 from its center while crossing star 1. The stars can overlap while the small transit takes place elsewhere on the visible disk. The main plane_sap6 prediction starts 11.9 minutes after mid-eclipse, when the combined brightness is changing rapidly. An error of seconds in eclipse timing could mimic a small transit.

## Sensitivity before scoring this eclipse

I used 123 complete primary eclipses from odd-numbered sectors to learn the typical light curve and its correlated residuals. The robust spline is evaluated at the actual observation times. Only the residuals and the additional transit signal are linearly interpolated onto a two-minute grid. I formed a weighted sum that cancels a constant, a slope, changes of eclipse depth and, for the primary test, the first-order change due to a timing shift. Weights use the residual covariance plus 850 ppm of white noise in quadrature. A predicted dip of exactly the expected size adds one unit to this score.

The other 160 complete eclipses in even-numbered sectors give comparison scores, excluding the target. The following rates are the fraction above the original 95th percentile after inserting the expected dimming at the sampled phases. I used the aperture measurements with timing shift removed.

| Path | Start in minutes | Scatter in depth units | Recovery |
|---|---:|---:|---:|
| plane_sap6 | 11.9 | 1.21 | 28% |
| tilt_sap6 | 22.3 | 0.97 | 29% |
| radial_sap6 | 12.2 | 1.20 | 27% |
| original | 7.2 | 0.53 | 56% |
| flex_sap6 | 21.8 | 1.01 | 28% |

**Decision.** Flag additional support only if plane_sap6 ranks among the top eight of 161 in both aperture and corrected photometry with timing shifts removed, and the amplitudes in each are within two robust control scatters of the expected unit increase above the control median. Show other fits descriptively. The two reductions share data. Stellar activity and season differences can shift scores, and the control ranks have no exact false-alarm interpretation.

[Source files and checksums](cmriseindex.csv) · [Sensitivity estimates](cmriseplan.csv) · [Test code](cmrise.py)

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmrise.py
    python cmrise.py --test

## Measured ranks

The [fixed rule](https://github.com/Krishiv-Thakuria/wonder/blob/2e26b64bd953d8d080b0ba54b6b96cd485a9e8b9/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMRISE.md) **fails**. For plane_sap6 the aperture estimate exceeds the control median by 1.30 depth units, or 1.07 robust scatters. The corrected estimate exceeds its median by 1.77 units, or 1.46 scatters. The dimming has the expected sign but is too common on unrelated dates to count as new support.

| Path | Aperture rank | Corrected rank |
|---|---:|---:|
| plane_sap6 | 25 | 9 |
| tilt_sap6 | 21 | 17 |
| radial_sap6 | 35 | 9 |
| original | 62 | 64 |
| flex_sap6 | 21 | 18 |

Ranks are out of 161 with the timing term removed. Without that removal the primary ranks are 34 and 15. The earlier onset of the original solution predicts a larger distortion than the measured one. This does not resolve the other discrepancies in [sector 26](CMLONG.md).

[All estimates](cmrise.csv) · [Comparison scores](cmrisescores.csv) · [Grid samples and weights](cmrisepoints.csv)
