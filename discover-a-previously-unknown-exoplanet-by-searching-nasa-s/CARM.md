# Can an early velocity signal predict later observations?

I retrieved 18,642 rows from [CARMENES DR1](https://dc.zah.uni-heidelberg.de/tableinfo/carmenes.rvs) (Ribas et al. 2023) and used the nightly zero point corrected velocity. I rejected flagged spectra and extreme uncertainties, grouped by integer Julian date, and took nightly medians. 122 series have enough nights and time coverage. I searched the first 72% of nights with a floating linear trend, adding up to three circular signals in sequence. Each new period comes from a residual Lomb–Scargle peak. I refit the amplitudes jointly and compare fixed predictions on the remaining nights after removing the mean prediction error.

[All 366 fits](carm_signals.csv) are ranked by training power times positive fractional reduction in held-out squared error. The first two recover [GJ 1265 b and GJ 3779 b](https://riull.ull.es/xmlui/bitstream/handle/915/25910/572703_1317552.pdf) at 3.651 and 3.023 days. This is a useful positive control. Stellar rotation can also predict future velocities, as for the [2.70-day rotation of J10564+070](https://www.aanda.org/articles/aa/pdf/2021/08/aa40605-21.pdf). The activity column gives the strongest single diagnostic power at the trial frequency, including the barycentric velocity. The amplitude column uses the numeric scale delivered by the service with no unit conversion. Missing diagnostics can give an all-NaN median warning.

## Independent instruments

I selected twelve fields by inspection for a second check with public [DACE](https://dace.unige.ch/) data. Target names follow the [survey list](https://carmenes.cab.inta-csic.es/gto/jsp/dr1Public.jsp) and common aliases. For each field I took the highest-ranked signal with gain above 0.12 and diagnostic power below 0.21. I projected just that component, holding period, phase and amplitude fixed. I removed a separate linear trend from both predictions and measurements for each instrument. The calculation assumes reduced Julian date equals BJD minus 2,400,000.

[19 comparisons](carm_external.csv) cover seven stars. Some HIRES reductions share observations. Six comparisons improve squared error. The highest correlation, 0.396, comes from twelve HIRES nights at the 105.28-day trial for GJ 3126. Its earlier 24.49-day component performed poorly in held-out data. None of these checks establishes a new planet. Extrapolation across many years is sensitive to small period errors, and the search considered many possibilities.

```sh
python carmenes.py
python carm_search.py
python carm_dace.py
python carm_test.py
```

The archive queries can change over time. A missing DACE identifier or too few usable nights skips that comparison.

## GJ 3126 follow-up

At the original period of 105.279948 days, deleting any one HIRES night leaves a positive fractional improvement between 0.063 and 0.266. Six SOPHIE nights, below the original count threshold, show an improvement of 0.038 that stays positive in each deletion. These small series are encouraging but the period matters. Increasing the period by a day gives −0.151 on HIRES with the same phase at the CARMENES reference time. Joint local fitting of both sinusoids to all 51 CARMENES nights moves the long period to 105.82 days, with an approximate local error of 0.40 days.

I also projected the fitted long-period coefficients onto the direction predicted from the first 36 nights. The corrected and uncorrected series give 2.37 and 2.43, and the cross-correlation velocity multiplied by 1,000 gives 2.23. The difference between the first and last thirds of the 42 usable spectral orders gives 0.41 ± 0.88 using clipped inverse variance weights or 0.31 ± 1.23 using medians. Errors here come from omitting individual nights. Agreement across reductions of the same spectra cannot establish a planet. Activity and observing cadence remain concerns.

I repeated the full three-stage search in [4,096 simulations](carm_controls.csv) with the original observing dates. In 18 of 2,048 velocity permutations, at least one stage achieved a ranking score as high as the observed 0.162. In 161 of 2,048 sign randomizations of residuals about the shorter sinusoid and trend, some stage matched it. For the second stage alone the counts were 9 and 14. Neither simulation reproduces time-correlated activity or adjusts for the selection of this field from 122 stars. The apparent agreement is too weak to establish a discovery.

After the commands above, run `python gj3126.py && python spectral.py && python carm_null.py 4096`. The archive [identifies G 244-47 as GJ 3126](https://simbad.idia.ac.za/simbad/sim-id?Ident=%40205757&Name=G+244-47&submit=submit).

## Does GJ 3126 show transits?

The seven retrieved QLP sectors cover only one event at the original circular prediction of 105.279948 days and BTJD 439.52911. That sector 18 event measures just 78 ppm at an assumed duration of 0.18 days. A nontransiting orbit is entirely possible.

For an exploratory timing search I refitted a velocity trend and sinusoids near 24.49 and 105 days over all available CARMENES nights. The best longer period shifted to 105.815 days. I allowed periods within nine units of the minimum chi-square, shifted each predicted center by as much as eight days and looked for pairs at three durations. The pair score is the weaker event's lower standardized depth across the two photometric reductions. [Best pairs](gj_pairs.csv) near 106.84 days give 4.60 for dips and 4.14 for brightenings at duration 0.11 days. Both signs select sectors 58 and 86.

The fitted [dimming depths](gjrobust.txt) in corrected light are 651 and 1,302 ppm versus 2,304 and 3,590 ppm in aperture light. Of [six comparison stars](gj_near.txt) on the same detectors at the same times, none shows large positive depths on both dates. One comparison star also dips by 674 ppm in corrected light in sector 58. At the second event several comparison stars brighten. These comparisons cannot exclude target-specific instrumental effects. Only two dips emerge after tuning the period and phase. The velocity prediction did not prospectively identify them. This falls short of a credible transit detection.

```sh
python carmenes.py
python archiveqlp.py gjsky.txt
python gjlight.py
python gjrobust.py
python gj_near.py
```
