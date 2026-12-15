# The same 12.90-day wave at three observatories

**One of 152 predictions passed a statistical screen. The known orbits explain it.** An extra planet at HD 74156 would be an especially misleading conclusion because the wave appears at several observatories on separate nights.

The [fixed tests](LEGOTHER.md) found [38 usable stars](legcoverage.csv) among [77 DACE queries](leginstruments.csv). The [nightly data](legvisit.csv) come from 20,948 retained entries, 4,843 channel averages and 4,574 distinct star-nights after removing the original Keck and APF dates and their immediate neighbors. The instrument codes include HARPS03/15, ESPRESSO18/19, CORALIE98/07, ELODIE, SOPHIE and UCLES. The original code's HARPS prefix does not include HARPN. Different references can report versions of the same observation. A check using one channel per instrument is below.

## What repeated?

The [controls](legctrlcheck.csv) pass 10 of 14 forecasts near known periods. No other controls pass. The 51.68-day control forecast for HD 74156 passes. On HD 1461 both the 5.77- and 13.49-day controls pass. On that star the additional 26.11-day wave has a factor of 0.096 on 241 separate nights and makes the predictions worse.

None of the [152 additional signals](legcheck.csv) passes the all-star test. Seven of [eleven preselected signals](legshort.csv) have sufficient coverage. For HD 74156 at 12.903816 days the held score is 2.559 on 52 ELODIE nights. Only 1,439 of 65,536 restricted maxima reach it. The plus-one fraction is 0.02197, just inside 0.025. Across all forecasts 22,356 maxima reach it. No other restricted signal passes.

## Predict the false positive directly

Use the [two catalog orbits](legthree.csv) published with the [California Legacy Survey](https://doi.org/10.3847/1538-4365/abe23c), keeping them fixed. The inner planet has period 51.6361 days and eccentricity 0.654. A non-sinusoidal orbit has power at multiples of its frequency. Removing two sinusoids still leaves power near one quarter of its period. I calculated both eccentric velocity curves at the actual exposure averages. I projected them through the identical nuisance and weight matrices used on the data. Values below are signed factors multiplying the Keck amplitude of 21.14 m/s.

| Series | Measured | Predicted by known orbits | Remaining |
|---|---:|---:|---:|
| Keck | 1.000 | 1.029 | −0.029 |
| APF | 1.440 | 1.434 | 0.006 |
| ELODIE, three references | 0.836 | 0.904 | −0.068 |
| ELODIE, largest reference alone | 1.443 | 1.577 | −0.134 |

The [Keck and APF calculation](legexplain.csv) uses catalog elements informed by those velocities. The [additional ELODIE calculation](legthird.csv) finds contributions of 0.734 from the inner and 0.170 from the outer orbit. Subtracting them gives a signed score of −0.49. The apparent extra planet vanishes.

## Dependence on repeated reductions

There are 4,597 distinct instrument/star/night combinations. Multiple reductions or modes can share a night. The preregistered test assigned them separate zero points and a common block sign. That handles some dependence while still overweighting repeated measurements. As a sensitivity check I kept only the best sampled channel of each instrument, leaving all 152 original comparisons in the pool even if coverage fell below the original threshold. This leaves 23 nights at HD 74156. [No signals pass](legsingle.csv). The [noiseless injections](legvisitinject.csv) recovered the expected signs and amplitudes on the original calendar. They check the algebra only.

## Reproduce

From this directory run the following offline.

    python legcheck.py --controls && python legcheck.py && python legthird.py

To rebuild the public inputs, use the [DACE protocol](LEGOTHER.md) and then run legthird.py. References and instrument names are retained in the nightly table. DACE is the Data & Analysis Center for Exoplanets at the University of Geneva, part of the Swiss NCCR PlanetS. See [DACE acknowledgments](https://dace.unige.ch/publications/).
