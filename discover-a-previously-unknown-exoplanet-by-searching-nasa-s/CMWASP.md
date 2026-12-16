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

## What the telescope recorded

The primary extraction drops by 42.9% in the raw column and 42.6% after correction during stellar eclipses. All three apertures see these deep eclipses. Typical scatter outside them in the primary extraction is 45,535 and 22,040 ppm respectively, much larger than our target signal.

| Flux and baseline | Positive nights | Fitted depth relative to original prediction |
|---|---:|---:|
| Raw linear | 1 of 3 | −0.89 ± 3.13 |
| Raw quadratic | 1 of 3 | −2.03 ± 2.04 |
| Corrected linear | 1 of 3 | −6.53 ± 4.23 |
| Corrected quadratic | 1 of 3 | −8.14 ± 4.89 |

A multiplier of one is the TESS depth at precisely the predicted times. This test fails. Neither zero nor one is more than two estimated errors away under any of the four reductions.

A particularly instructive false lead is radial_pdc6. Its raw linear fit measures 7.55 ± 1.46 times the prediction, with similar results in both shared extractions. Changing to a quadratic gives −5.38 ± 1.49. The corrected linear and quadratic fits give −1.37 ± 1.07 and 0.41 ± 1.53. No alternative passes all four comparisons. Counting catalog entries as separate confirmations would have been misleading.

[Stellar eclipse checks](cmwaspid.csv) · [Individual nights](cmwaspdepth.csv) · [Combined tests](cmwaspfit.csv) · [Frozen design](https://github.com/Krishiv-Thakuria/wonder/blob/8e43a94bf818205059b48cec336b9be4451d6d87/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMWASP.md)
