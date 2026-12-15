# Following a moving star

**Two known planets reappeared when I let the transit times shift with the motion of the star.** These are calibration checks. The new survey covers [61 other binaries](cbstars.csv) whose test quarters remain reserved.

![Observed dimming and a comparison against gravitational dynamics](cb47.png)

## Why the catalog period missed the signal

The first [pilot](cbpilot.csv) used all available quarters for six known systems. It searched within 0.6% of each catalog period, trying stationary, prograde and reversed motion. In Kepler-47 the leading prograde dip in this interval scored 7.35 at 49.445 days. Its crossings failed a timing check.

I integrated both stars and three planets from the barycentric initial conditions in [Orosz et al. 2019, p. 53](https://arxiv.org/pdf/1904.07255). At the reference instant the inner planet's relative position and velocity give a two-body period of **49.46431 days**. In the five-body calculation a line through the times when the planet crosses the primary gives **48.01841 days per cycle**. The period at a single instant need not equal the mean interval between crossings around two stars. Searching a very narrow range around that initial period can miss the planet.

[The integration](cbgravity.py) uses Newtonian point masses, minima of the projected separation, a 0.0045 AU radius cut and a front-side requirement. It predicts all 31 model crossings in [Table 2](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/AJ/157/174/table2) with a median absolute discrepancy of 1.68 minutes and maximum of 5.81 minutes. These are comparisons with the authors' model, including data gaps. They do not represent 31 new measurements. I did not include light travel time or forces beyond point gravity.

## Search without supplying the planet period

I estimated the position of the primary from the stellar eclipse period B and reference eclipse E. For a circular edge-on pair and a straight prograde transit chord I assigned each exposure at t the coordinate

    x = t + u B sin(2π (t−E)/B) / (2π)

Here u is the ratio of projected speeds at conjunction. An approximately uniform sequence in x gives irregular crossing times in t. This also changes the time spent crossing the star. The full problem includes eccentricity, precession and tilted orbits. See [STANLEY](https://arxiv.org/abs/2101.03186) for a more complete treatment. The integration above checks one known planet and never supplies candidate timings to the survey.

The [scan](cbscan.py) covers 4–10 binary periods up to 145 days, seven positive speed ratios and a stationary comparison. It excludes Kepler-16 because four binary periods exceed the cap. Kepler-453 b itself orbits beyond the cap. The original pilot and the published times informed development, including the grid near Kepler-47 b. This calibration therefore gives no unbiased survey completeness estimate.

| Leading dip | Fitted interval in x | Positive windows in training | Positive in separate quarters | Test score |
|---|---:|---:|---:|---:|
| Kepler-47 b | 48.02231 d | 13/14 | 7/7 | 4.71 |
| Kepler-38 b | 103.73747 d | 7/7 | 3/3 | 6.58 |

For Kepler-47 b the simple search predicts timing shifts of up to 13.2 hours. Its [median absolute timing difference](cb47.csv) from the integration is 19 minutes, with a worst error of 165 minutes. For Kepler-38 b all six unblended measured midpoints from [Orosz et al. 2012, Table 1](https://arxiv.org/pdf/1208.3712) fall within half a reported duration of the prediction. No other dip cleared both test thresholds in this five-field exercise.

**A false brightening matters too.** At 103.73059 days in Kepler-38 the strongest apparent rise passes both tests. All 11 windows put the predicted transit in the earlier comparison interval. Across four test visits the median flux residuals in the left, middle and right bands are −321, +45 and +3 ppm. The left band makes the middle look bright. The [individual measurements](cb38.csv) average the two reductions. They use unrounded exposure coordinates and are diagnostic. Any apparent discovery needs independent checks of both sides, eclipse contamination and alternative explanations.

## Rules for the separate survey

The [Villanova catalog](https://keplerebs.villanova.edu/search) snapshot has 2,920 rows for 2,907 objects. [Selection code](cblist.py) removes duplicate IDs, entries already in two earlier Kepler searches, and ten systems matched to known transiting circumbinary hosts in the [NASA archive](https://exoplanetarchive.ipac.caltech.edu/) within 20 arcseconds. I used 5–25 day binaries brighter than Kepler magnitude 15 with two narrow, unequal eclipses approximately half a cycle apart. This favors roughly circular binaries with a recognizable primary. It cannot exclude every literature candidate.

Only quarters with number modulo three unequal to one enter the fits. The [light curve code](cbflux.py) masks both stellar eclipses, removes a running median and six orbital harmonics, and measures local dips in SAP and PDCSAP separately. These reductions share pixels. The score is the smaller of the two sums of clipped standardized contrasts divided by the square root of the window count. It is not a Gaussian significance. Trial widths in x are 0.12, 0.20, 0.32 and 0.48 days. The code requires six training events in at least three quarters. For each sign it retains up to four moving predictions separated in period by at least 0.8% among speed and width winners, plus one stationary comparison when available.

After locking the predictions, score quarters 1, 4, 7, 10, 13 and 16 at unchanged coordinates. Require at least three positive events across two or more quarters, score ≥3.5 and score ≥2 after removing the strongest contribution in each reduction. Compare to 8,192 sets of random phase offsets shared within a quarter and star, with the same fraction of each trial period. Use the maximum across both signs and all survey fields. At most 408 maxima may match or exceed the score. The primary test uses just the first moving forecast of each sign. A second test includes all ranks and stationary trials. Keep the known fields separate. Binary harmonics and residual variability can defeat phase randomization, so passing these screens only earns further scrutiny.

## Reproduce

From the project folder with README dependencies installed, audit the compact calibration data and redraw the figure offline.

    python cblist.py
    python cbaudit.py --controls
    python cb38.py
    python cb47.py

For the independent calculation and public model-time check, run `python cbgravity.py`. The original Kepler products are listed in [training](cbcontrol_train.csv) and [test](cbcontrol_test.csv) manifests. To fetch and remeasure them from a clean checkout use

    c++ -std=c++17 -O3 cbfold.cpp -o cbfold
    python -c 'from beatfetch import run; run("train",fields="cbcontrols.csv",prefix="cbcontrol_"); run("test",fields="cbcontrols.csv",prefix="cbcontrol_")' --cloud
    python cbcontrol.py
    python cbscan.py --controls
    python cbtest.py --controls --train
    python cbtest.py --controls
    python cbaudit.py --controls
    python cb38.py --measure
    python cb47.py

The saved catalog snapshots fix the field list. To refresh them explicitly, use `python cblist.py --fetch --pack` in a separate copy.
