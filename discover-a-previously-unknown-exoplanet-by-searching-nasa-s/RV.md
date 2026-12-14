# HD 17970 • a 72-day stellar velocity signal

![HD 17970 velocity measurements over orbital phase](velocity.png)

**Exploratory lead, no planet claim.** In a separate ground-based search, the strongest unmatched result by training power times later correlation was GJ 3187 = HD 17970 = HIP 13388 = [TIC 178170409](https://exofop.ipac.caltech.edu/tess/target.php?id=178170409). A 72.215-day trial in the earlier 53 nights correlated at 0.78 with the last 21. We used the later scores to select the star. A joint circular fit to all 74 nights in a newer reduction gives 72.30 days and 1.72 m/s semi-amplitude. For 0.85 solar masses, the implied minimum companion mass would be about 10 Earth masses.

## Reproduce this star

From the challenge directory with packages listed in README.md, run

```sh
python check_rv.py
python doppler.py
python rv_null.py
python rv_light.py
python conjunction.py
```

The [Perdelwitz et al. HARPS table](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A+A/683/A125) uses the same spectra as the first search. The SERVAL and DRS velocities agree on the period. The fit includes a trend, a step at the 2015 instrument change, and 1.5 m/s added in quadrature to quoted errors. The period is 72.19–72.50 days over the middle 68% of 1,500 night resamples within a narrow local search. Removing one calendar year at a time keeps the top period within 72.2–72.4 days. The H-alpha, line-width and chromatic indicators have low power at this period. These diagnostics leave activity and instrumental effects possible.

**Seasonality is the main concern.** Searching a grid over 1.2–80 days with a trend and offset, none of 2,000 permutations of standardized residuals match the peak. Randomly changing signs by observing year preserves more time structure and 7 of 2,000 match or exceed it. There are few distinct years, and these are single-star tests after selecting from hundreds. Modelling five annual harmonics moves the highest peak to 40.57 days. A fifth of a year is 73.05 days. A new measurement taken when competing fits disagree would help.

## Search for transits

The [extrapolated conjunctions](windows.csv) assume a circular orbit, a receding-positive velocity convention and no activity. We examined MIT QLP TESS light curves and a TESSCut aperture from sector 106. QLP returned 404 for 106 and 107. Sector 106 has an apparent 288 ppm, eight-hour dip at BTJD 4247.816, but it overlaps a data gap from 4247.863 to 4248.083 and sits near another interruption. It fails a continuous coverage test. Other windows do not provide a convincing repeating transit. [Window scores](conjunctions.csv) are maxima over correlated trials divided by robust local scatter, not significances. This search does not exclude shallow, eccentric or non-transiting companions.

## Reproduce the population screen

```sh
python rv_fetch.py
python velocity.py
python aliases.py
```

The [Trifonov et al. archive](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A+A/636/A74) supplied 210,862 of 212,562 rows. Truncated downloads led us to omit inclusive record ranges 5646–6234, 32543–32975 and 81292–81969. Rerunning uses the same ranges. The screen keeps unflagged finite corrected velocities with positive errors below 15 m/s, removes instrument medians, clips extreme values and combines nights by median. The initial cleaning uses all epochs. Of the stars, 255 had at least 60 usable nights and sufficient span. We chose the peak using the first 72% of nights and tested its waveform on the rest after separate trend removal.

[Screen table](crossmatch.csv) includes name and 60″ positional matches to the NASA Exoplanet Archive composite table. A 2% period match tagged 54 stars, including known positive controls GJ 436 and HD 103720. Missing a tag cannot establish novelty. Some signals are already published without confirmation, are aliases, or originate from stellar rotation. No exhaustive literature search or independent telescope confirmation has been completed.
