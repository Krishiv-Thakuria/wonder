# A possible change in the transit duration of TOI-1438 c

The **known** planet c appears to take longer to cross its star in the later observations. Planet b shows much less change. A shift in the orbit could do this, but so could a chance distortion of the first year's transits. This is a follow-up to the [timing test](GRAVITY.md). Neither the duration change nor an association with the proposed extra planet is established.

![Fitted transit profiles and observed duration by era](duration1438.png)

### Three separate fits

I let the transit center, impact parameter and light loss scale vary between observing eras. Durations are model estimates from first to last contact. They depend on the assumed stellar and orbital properties. Here are the results for planet c, in minutes.

| TESS extraction | 2019–20 | 2021–22 | 2023–24 |
|---|---:|---:|---:|
| Pipeline corrected | 90.1 ± 2.4 | 101.0 ± 2.3 | 102.6 ± 2.0 |
| Pipeline raw | 89.9 ± 3.2 | 100.1 ± 2.7 | 103.1 ± 2.4 |
| 32″ aperture | 90.5 ± 3.6 | 100.2 ± 2.7 | 102.4 ± 2.2 |
| 52″ aperture | 89.7 ± 3.0 | 99.3 ± 2.4 | 103.1 ± 1.7 |

Almost all of the change is between the first and second eras. This comparison cannot establish a steady drift. The two aperture reductions use public target pixels and different selection rules. All four measurements for a given date share the same TESS exposures.

### Two models

* I first fit a symmetric trapezoid to the [known transit windows](chordphot.csv.gz), with a linear drift in depth, center, duration and ingress length. The inferred first and last contacts can move substantially with the ingress length. The width at **half depth** is less sensitive. Its fitted slope ranges from +149 to +199 seconds per year across raw and corrected flux with local lines and quadratics for c, and +20 to +40 for b. [Trapezoid table](chord1438.csv) includes tangent estimates of deleting each sector, a fixed-ingress check and an artificial 90 s/yr width change applied to a reference trapezoid. That artificial increment is recovered unevenly, especially in the raw series. It checks the pipeline only. Early fits used bounds close to the solution. The reported fits instead bound the two endpoint widths and ingress lengths separately and use three starting shapes.
* I then used the [published circular solution](https://arxiv.org/html/2508.21533v1) for the period, size ratios (0.0341 and 0.0308), scaled orbital radii (14.5 and 21.6) and quadratic stellar limb darkening (0.395, 0.235). I integrated the obscured light in rings and averaged six samples per two-minute exposure. Each event has its own quadratic baseline. For [the two circular apertures](chordpixel.csv.gz) I also fit two pointing terms per event. Masks exclude other transits including the 2.46-day lead. There are 131 b and 64 c events in the light curves, 136 and 68 in the images. Pixel windows extend four hours each side of center. Both use samples with no quality flags.

The [joint physical fits](chordmodel.csv) allow linear changes in center time and light loss scale. With an additional linear change in impact parameter, the local duration slope for c is +164, +177, +166 and +189 s/yr in the table's order. Planet b gives +22, +24, +6 and +5 s/yr. For corrected c the fitted impact parameter slope is −0.00737 stellar radii per year. Adding this one parameter improves the weighted sum of squares by 8.18. For b the improvement is only 0.40.

The plotted errors and table uncertainties are local linear approximations from clustering fit residuals by TESS sector. They can understate the uncertainty in a nonlinear fit with a small number of seasons. No correction for exploratory choices, correlations between sectors or the number of systems examined is included. In particular, dividing a slope by its local error is a poor way to assess significance here. Repeated variations of the same exposures cannot provide external confirmation. The proposed inner transit is masked throughout.

### Reproduce

Run in the challenge directory after installing the packages listed in the README. The two small compressed tables contain derived, baseline-subtracted transit windows. Times are seconds from the reference ephemeris and fluxes are in parts per million. In the results, col 1 means corrected or 52″ and col 0 means raw or 32″.

```sh
python chord1438.py
python chordmodel.py
python durationplot.py
```

To derive all windows from scratch, run `python chord1438.py --save` and `python chordpixels.py` before the physical fits. These download 38 public TESS light curves and 38 target pixel files. The [light curve](chordfiles.csv) and [pixel](chordpixel_files.csv) manifests contain their original names and SHA-256 hashes. Compare numerical outputs within rounding tolerance. Compressed files include timestamps.
