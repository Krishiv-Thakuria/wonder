# HIP 82633 • TIC 447536804

![Two independent time ranges, both used for selection](hip.png)

The [paired sign search](SWEEP.md) identified a small repeating dip. In the recent data it ranks only 4.65 by the local score, among many other trial signals. Its appeal is consistency in earlier sectors at the unchanged prediction. Looking at these historical data helped select this lead. Neither set remains blind.

Period 8.028271186151134 days, epoch BTJD 4075.107654590132 and trial width 0.12375 days. All [16 fitted depths](hip.csv) are positive in corrected photometry, with mean 69.7 ± 10.6 ppm. Six older windows average 58.7 ± 18.8 ppm and ten recent ones 76.3 ± 13.0 ppm. Raw aperture mean 72.6 ± 21.4 ppm. Alternating corrected depths 80 and 59 ppm. A half-period check shows a **brightening** of 21 ± 6 ppm. This could reflect variability or processing. The fitted northward deficit offset of −0.83 ± 0.39 milliarcseconds in the photocenter warrants a blend check. These are event scatter estimates.

A radius of 1.569 solar radii from the light curve header would imply about 1.4 Earth radii in a simple undiluted depth conversion. This is a lead requiring separate observations, source tests and corrections for the search size. No planet or novelty claim.

```sh
python products.py hip.txt
python hipcheck.py
```

The plot uses separate local linear fits to visualize the data. The reported depths use a tapered window and simultaneous linear pointing terms. The script compares with no pointing terms and with quadratic terms.
