# Could SuperWASP have seen the CM Draconis signal?

I used the timestamps and quality flags in three public [SuperWASP DR1](https://wrap.warwick.ac.uk/id/eprint/3408/1/WRAP_Wheatley_first_WASP.pdf) light curves before measuring any dips. [1SWASP J163420.45+570938.4](cmwaspfiles.csv) is the primary extraction, close to the binary's J2000 position. The other two apertures share more than 18,870 of its 18,934 exposures. They cannot supply independent evidence.

I interpret the [NASA Exoplanet Archive time column](https://exoplanetarchive.ipac.caltech.edu/docs/SuperWASPProcessing.html) as HJD UTC and convert to approximate barycentric TDB. I use flag 32 for both flux columns, mask mutual eclipses within 0.065 days of either star's eclipse phase, and project the [17 existing trajectories](CMNEXT.md). I require four or more measurements with expected loss at least 500 ppm and at least five below 10 ppm on each side from the same camera within 0.155 days of the midpoint of the sampled core.

The [original trajectory](CMORBIT.md) covers three bracketed crossings. I choose this as the primary historical test because of its coverage and its [earlier prediction of a pair](CMRESERVE.md). The main future forecast plane_sap6 has only one bracketed crossing. [All counts](cmwasp.csv) · [All windows](cmwasptimes.csv)

| Orbit | Core | Before | After |
|---|---:|---:|---:|
| −169 | 29 | 35 | 16 |
| −168 | 28 | 48 | 16 |
| −166 | 15 | 40 | 8 |

## Decision fixed before the comparison

Check first that primary stellar eclipses dim each extraction by over 10%. Fit FLUX2 and SYSREM-corrected TAMFLUX2, separately with linear and quadratic baselines and one multiplier of the projected TESS depth per night. Use robust inverse-variance regression. For each night take the largest error from quoted uncertainties, robust residual scatter, and residuals grouped in 10 and 20 minute blocks with two choices of boundaries. Combine nights by inverse variance.

Flag a lead only if the primary extraction and original model give a joint depth above four estimated errors, positive depths in at least two windows and a positive total gain at the unscaled prediction, in both columns under both baselines. Report alternatives descriptively. Systematic noise, blending, different colors and the long extrapolation make this a difficult test. A pass would merit follow-up. A miss alone would tell us little.

Run `c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so` then `python cmwasp.py` to reproduce the predictions, and `python cmwasptest.py` to compare them with the photometry.
