# Why six repeating dips do not establish a planet around two stars

We tested [1,058 fixed forecasts](CBLOCK.md) against [329 additional Kepler quarters](cbfiles_test.csv). The two searches produced 6,743 usable event measurements on the same observations. These counts include brightening controls, overlapping windows and multiple predictions per binary. **I would advance none of the dips as a new planet candidate.**

## Which predictions survived?

| Search | Sign | Windows for both signs | Basic cuts | Leading forecast screen | All forecasts screen |
|---|---|---:|---:|---:|---:|
| [Original](cbtest.csv) | dip | 3,637 | 15 | 4 | 6 |
| Original | rise | | 19 | 3 | 6 |
| [Revised](phasetest.csv) | dip | 3,106 | 2 | 2 | 0 |
| Revised | rise | | 4 | 3 | 2 |

Taking the maximum over **both methods and both signs** at each of 8,192 comparison shifts gives [six dips and eight rises](cbjoint.csv) passing at least one screen. All six dips come from the original search. The leading-only and all-forecasts screens are separate. Their union is descriptive. A shift changes which part of the stellar orbit is sampled, so the test can rate structures tied to a particular binary phase very highly.

All 14 periods are within 0.002 binary cycles of a whole multiple of the stellar period. What happens on the cycles that a planet would skip? I repeated each measurement in the same projected coordinates, shifting it by integer stellar periods through the intervening cycles. See [all measurements](cbinterleave.csv) and [counts](cbcomparison.csv). Positive means dimming for the dips below.

| KIC | Period in days | Positive at forecast | Positive on skipped cycles |
|---|---:|---:|---:|
| 4245897 | 45.0313 | 8/8 | 29/29 |
| 4245897 | 56.2889 | 5/5 | 27/27 |
| 2860594 | 21.9998 | 18/20 | 53/59 |
| 2860594 | 22.0002 | 19/21 | 53/59 |
| 10549576 | 81.8102 | 4/4 | 11/35 |
| 9971475 | 53.5677 | 8/8 | 27/60 |

The first two periods put the projected center inside the eclipse mask, as expected from [V583 Lyr](SKIPPED.md). On the next two, the extra cycles look essentially the same. The last two are more interesting. Why only every ninth or tenth orbit?

## Two clocks line up

I hid all proposed crossings out to 0.9 template widths on each side, excised the stellar eclipses, then fitted a quadratic and six harmonics of the binary per quarter. In the remaining **training** data the [strongest brightness waves](cbfrequency.csv) between 0.2 and 3 cycles/day complete **67.0135 and 27.0133 cycles** per proposed orbit. The search picked times when two repeating patterns nearly coincide. KIC 10549576 is also listed as a likely pulsator by [Lurie et al.](https://doi.org/10.3847/1538-3881/aa974d). The physical origin of the second wave is uncertain.

For each quarter I fit six additional sine and cosine pairs to the non-hidden data, selecting frequencies sequentially on corrected flux. I used the same frequencies with separate coefficients for raw flux. Then I measured the center against the two sidebands in both model and data, matching the actual telescope gaps. The stellar fits predict a dip at **all 12** usable held times.

| KIC | Flux | Measured depth (ppm) | Model (ppm) | Remaining depth (ppm) |
|---|---|---:|---:|---:|
| 10549576 | corrected | 5,770 | 5,874 | −104 ± 397 |
| 10549576 | raw | 5,750 | 5,909 | −159 ± 370 |
| 9971475 | corrected | 4,037 | 3,643 | 394 ± 434 |
| 9971475 | raw | 4,060 | 3,799 | 260 ± 285 |

![Observed points and predictions in all 12 windows](cbwaves.png)

The shading marks the predicted interval, orange points were hidden from the fit and the curve is the stellar model. Cycle numbers refer to the proposed orbit. [Individual contrasts](cbwave.csv), [plot data](cbcurves.csv), [coverage](cbwindows.csv) and [adjacent data](cbraw.csv) are included.

This explanation is retrospective. It uses neighboring points in the same test quarters and misses some absolute brightness levels. Errors are scatter-based standard errors over windows, which can be correlated. Raw and corrected flux share pixels. The selected training windows on KIC 10549576 do have a residual of 1,616 ± 429 ppm in corrected flux. It disappears in the reserved sample. These measurements leave room for smaller signals.

## Reproduce

Offline from the published files, run

    python cbaudit.py && python cbaudit.py --phase
    python cbjoint.py && python cbinterleave.py
    python cbwaves.py && python cbwaveplot.py

To remeasure from the telescope archive, complete the [training builds and downloads](CBLOCK.md), then run

    python -c 'from beatfetch import run; run("test",fields="cbstars.csv",prefix="cbfiles_")' --cloud
    python cbtest.py && python cbtest.py --phase
    python cbjoint.py && python cbinterleave.py --measure
    python cbcrossing.py && python cbwaves.py --measure && python cbwaveplot.py
