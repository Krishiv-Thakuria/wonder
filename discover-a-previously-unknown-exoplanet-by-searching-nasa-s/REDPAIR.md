# TOI-6257 with the brighter neighbor

## Can two stars masquerade as one planet by alternating eclipses?

The [bright-star transit model](PAIR6257.md) predicts the separate dates better in 15 of 16 comparisons. This is one test under several correlated assumptions. It does not give a 15-in-16 probability of a planet. A single object crossing the faint star is a separate possibility.

Refit the doubled-period pair across the same 39 TESS windows, now using [red-band light ratios](REDLIGHT.md). Model the binary in both orientations. Choose by improvement on the fitting dates alone. The four cases below are the SVO slope estimate with the original mass scale, that estimate with the mass scale multiplied by the fourth root of the light increase, the photon-weighted estimate with flat boundary extrapolation, and the Gaia RP contrast. Both products share the same underlying images on their common dates.

The numbers give the improvement in the bright-star planet fit **minus** that for the binary on the comparison dates. Positive values favor the bright-star template. For rows using all dates, the comparison is on the fitting data. These are weighted scores with no correction for model complexity. The planet benchmark here uses its original dilution. Its fractional correction from the additional light is below 0.3%.

| Fit on | Score on | Product | SVO | SVO scaled mass | Photon | RP proxy |
|---|---|---|---:|---:|---:|---:|
| All | All | Corrected | 4.34 | 3.63 | 4.49 | 4.34 |
| All | All | Raw | 4.57 | 3.94 | 4.71 | 4.54 |
| Two-minute | Full-frame | Corrected | 2.01 | 1.83 | 2.05 | 3.23 |
| Two-minute | Full-frame | Raw | 0.27 | −0.46 | 0.37 | 0.23 |
| Full-frame | Two-minute | Corrected | 12.21 | 15.40 | 12.73 | 11.37 |
| Full-frame | Two-minute | Raw | 17.06 | 17.43 | 11.43 | 16.80 |

The difference is small in one direction. Several binary fits reach the imposed upper limit on eccentricity (0.92). The search restricts orientation, mass, luminosity, limb darkening and contact geometry. Other binaries remain possible.

## What would the resolved images show?

The revised best fits on corrected TESS data predict a peak loss of **3.1–5.9%** on the Gaia visit during September 2015. The actual estimate is 0.63% with 2.37% robust baseline scatter. On the first May 2011 Pan-STARRS image they predict a loss of **6.1–8.0%**, against a brightness increase of 7.15% with a curved background. Results depend on subtracting the halo of the brighter star. The four solutions using raw TESS photometry predict **no eclipse** at all 68 Gaia and eight measured Pan-STARRS visits. Those observations therefore constrain only some models.

[48 fits](dr4pair.csv) · [24 comparisons](dr4compare.csv) · [608 date checks](dr4history.csv)

    python dr4pair.py
    python dr4history.py

For an offline check of the published fit table only the second command is needed. It regenerates both eclipse shapes, checks them against the fitted parameters and compares every visit.
