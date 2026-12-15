# What the second telescope saw

**None of 308 additional predictions passed.** The [Keck forecasts](LEGACY.md) and test were published before examining the selected APF velocities. A [separate control run](legctrltest.csv) passed 21 of 23 predictions close to known periods, plus two aliases of a known planet. That is conditional on Keck selecting those periods first. It is not a completeness measurement.

![Held velocity scores and the signals explained by known orbits](legfig.png)

The second instrument contributes [22,994 exposures on 11,435 nights](legapf.csv). The 95th percentiles of the largest score in 65,536 common calendar-block sign draws are 3.264 for the additional predictions and 2.982 for the controls. The [top additional score](legtest.csv) is 2.979 for HD 74156 at 12.90382 days. It beats all but 14 individual draws, but 11,807 survey maxima equal or exceed it.

## Known orbits masquerading as new ones

I used the published [two orbits per system](legthree.csv) from [Rosenthal et al.](https://github.com/leerosenthalj/CLSI/blob/689d49178f8cab5a0c8d5291035786423c530953/legacy_tables/planet_list.csv) to synthesize velocities at the actual observing times. I used a Keplerian model, interpreting tc as inferior conjunction and w in radians. With weights, phase and nuisance regressors held fixed the real projection splits exactly into a synthetic contribution and a residual. These catalog parameters use both instruments, so this is a diagnostic after testing.

* [HD 74156 b](https://exoplanetarchive.ipac.caltech.edu/overview/HD%2074156%20c) has an eccentric 51.64-day orbit. The short peak near a quarter of that period has an APF amplitude factor of 1.440. The published pair alone predicts 1.434. The Keck factor falls from 1 to −0.029 after subtracting those orbits.
* The two unexpected control passes at 1.471 and 1.477 days on [HD 187123](https://exoplanetarchive.ipac.caltech.edu/overview/HD%20187123) disappear as well. Sampling the published orbits accounts for both signals to within 0.006 of the forecast amplitude. A different instrument can preserve the same daily ambiguity.
* [HD 156668](https://exoplanetarchive.ipac.caltech.edu/overview/HD%20156668) has a weak 22.02158-day Keck prediction of 0.828 m/s. Its APF factor is 1.079. The published orbits account for −0.003. But the APF score is only 2.45, exceeded or tied by 52,209 survey maxima. Several nearby peaks in the Keck data and the [reported rotation period of 51.5 days](https://doi.org/10.1088/0004-637X/726/2/73) make stellar variability a concern. This is an exploratory target, not a discovery.

## An independent photometric question for HD 156668

The [Archive identification](host156.csv) is TIC 257715493. I chose this target after the velocity comparison. Before fetching its [five TESS light curves](files156.txt), I froze the Keck timing, a combined local fit within 0.04 days of the Keck period, and [2,048 variations](legbank.csv) of that fit. The combined model fits both instruments with separate nuisance terms and noise scales. I use linearized residual sign changes in common 28-day blocks to estimate local scatter. This omits aliases, eccentricity, selection uncertainty and correlations across blocks.

A circular interpretation gives [22.03132 days, 0.857 m/s and inferior conjunction at BJD 2459494.091](legtime.csv). Local timing scatter of 1.55 days exceeds the expected central crossing time of 4.28 hours. Holding the stellar mass and radius at 0.785 and 0.775 solar, this would mean about 3.2 Earth masses times the inverse sine of inclination, 0.142 au and 553 K for zero albedo and full heat redistribution. A transit is geometrically unlikely.

Test both central predictions and the whole bank on TESS sectors 25, 26, 52, 53 and 79. For each, compare both signs, raw and corrected photometry, and durations of 0.090, 0.120, 0.160 and 0.212 days. Use the weaker of the two quadratic scores with three or more usable events across at least two sectors. Compare the largest score to at least 4,096 maxima after independent phase offsets per sector shared across forecasts. A dip of interest must beat 99% of those maxima, have three positive events in both reductions and survive a straight-line baseline at score two or more. A rise or failure warrants reporting too. This is a follow-up on a weak signal, not a fresh planet claim.

## Reproduce

From this folder after installing the README dependencies, regenerate the two sets of statistical comparisons, the [explanation table](legexplain.csv), timing predictions and figure offline.

    python legtest.py --test && python legalias.py && python legtime.py && python legfig.py

For the source tables, also run legdata.py as described in [the protocol](LEGACY.md), then run the following in the same working directory.

    python "$SRC/legdata.py" --test
    python "$SRC/legalias.py" --extract

Use the frozen prediction files for the locked test. The maxima can be regenerated in seconds. The published Keplerian elements and estimated velocity amplitudes here are for diagnostics only.
