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
