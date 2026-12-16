# CM Draconis, a possible planet orbiting two red dwarfs

**Candidate signal. Independent confirmation is still needed.** Two faint dips recur roughly every 27.93 days. The time between the dips changes as the stars move. A single object passing in front of both stars could explain much of the pattern. The original trajectory predicted two dips in a separate visit, about 8 hours 38 minutes apart. Both appeared. The same trajectory has trouble with another visit, and all the convincing measurements to date come from TESS.

![Predictions published before retrieving the September 2022 measurements and what TESS recorded](cmproof.png)

## Check it yourself in one file

Save [cmquick.py](cmquick.py) in an empty directory. It works by itself. You need Python, NumPy and Astropy.

    python -m pip install numpy astropy
    python cmquick.py --one

This downloads [the two-minute FITS file for sector 56](https://stpubdata.s3.amazonaws.com/tess/public/tid/s0056/0000/0001/9957/4208/tess2022244194134-s0056-0000000199574208-0243-s_lc.fits) from NASA's public archive, verifies its checksum and reads the aperture fluxes. Expect two drops of about **1,564 and 1,461 parts per million**. The predicted pair ranks first among 17 usable dates at the same binary phases. [One-file result](cmquick56.csv)

For the full set of comparison visits run `python cmquick.py`. The script checks all ten files. It finds [14 dimmings in 15 measured windows](cmquick.csv). One window in sector 76 contains a bright spike and has a small net brightening. Sectors 77 and 80 have no usable predicted events. Sector 85 has only one window with enough reference points on both sides. Of seven visits with two windows, six predicted dates rank first in their visit, and one ranks second.

The shortcut takes the median brightness in each window and compares it with two medians measured 10 to 65 minutes before and after the window. It skips poor-quality samples and the binary's mutual eclipses. It keeps flares. The 2024 windows come from the original reverse prediction on a one-minute grid. The two 2022 windows use the published physical model's start and end times. The exact tests below use different boundaries, fits and quality cuts, so their depths differ. This is a separate calculation by the same analyst on the same observations. It is not an independent discovery or a new significance test.

## What was predicted in advance?

| Step | Record | What happened |
|---|---|---|
| Find a repeating pair | [Frozen paths and rules](https://github.com/Krishiv-Thakuria/wonder/blob/a7682bbbb15bf20c37cb55d64a224c55e0a1c5dc/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMDRA.md) | [All 13 covered windows dimmed](CMTEST.md) across seven comparison orbits after cleaning. The initial ranking had a [direction label error](CMORIENTATION.md). Direct position checks reproduced all 216 comparisons including four passes from one family. |
| Fit gravity and predict another visit | [Frozen orbit and comparison](https://github.com/Krishiv-Thakuria/wonder/blob/04f898b725f1dad7ae17e217b8854ad124d0023e/discover-a-previously-unknown-exoplanet-by-searching-nasa-s/CMORBIT.md) | [Both predicted dips appeared](CMRESERVE.md) in sector 56. The original raw measurements give 1,275 and 1,010 ppm, shallower than predicted. |
| Future check | [Dates and observing details](CMNEXT.md) | A possible ground test is January 8, 2027 in California. TESS could see a pair on June 24–25, 2027 if current plans yield usable photometry. No new observing time has been arranged. |

## What the physics suggests

[Linking pairs of local dips](CMBLINDPAIRS.md) recovers 27.93294 days without supplying the period. Four dips in two visits give the highest score across ten other visits. The comparison reuses existing TESS data and omits sector 26.

[NEOWISE](CMWISE.md) recorded five exposures during predicted dimmings in two visits. The noise is too large for an independent detection.

The [updated January and June forecasts](CMNEXT.md#what-happens-if-sector-26-is-left-out) diverge when sector 26 is excluded. [Compare the two sets of predictions](cmoptions.png).

[Omitting three difficult visits together](CMELLIPTIC.md), the six updated orbits all predict sector 86 successfully and five predict sector 16. All six miss sector 26, even when allowing for a noncircular orbit and light travel time.

[Using one crossing to time the other](CMSHARE.md) improves the prediction more in the real data than in 256 simple-orbit simulations. Almost all the net improvement comes from three visits. The cause remains unresolved.

[Inserting predicted transits on other dates](CMHIDE.md) and refitting the orbit produced two misses as poor as the observed pair in only **4 of 256 simulations**. This challenges the simple orbit. Each sector supplied only 7 to 17 different noise samples.

[Adding the earliest half-hour observations](CMFIRST.md) improves some predictions of sector 26. All five previously failing geometries still miss it.

[Checking the size against each star](CMRADIUS.md) gives compatible radii for four of six paths, including both tilted paths based on smaller published stellar radii. Two paths disagree. The original stellar geometry fits the mutual eclipses poorly under the simple brightness model used for that check.

[Sliding the two stars around their orbit](CMBEAT.md) puts the 2024 dips near the positions predicted from stellar eclipses. Exchanging the two similar stars can give nearly the same result.

Using just eight earlier visits for fitting, [one forward orbit predicts the shifts in both dips](CMRACE.md) better than two regular clocks in all seven covered visits in the later comparison. I designed this check after seeing the data.

The crossed stars are unresolved. Their projected separation and the timing between dips imply a [speed close to the expected orbital speed](CMGEOMETRY.md). A [forward trajectory](CMORBIT.md) fits the short pairs better than a reverse one. The stars are similar, and the data do not establish the direction. The fitted orbital scale is roughly 0.138 AU. [Simpler fits](CMQUIET.md) give a radius of 1.34–1.50 Earth radii. The original short-pair fit gives about 1.55 Earth radii. These numbers assume the dimming comes from a small opaque object at the binary.

The original model estimates roughly 58% of Earth's incident energy and an equilibrium temperature around 223 K at an assumed albedo of 0.3, or 243 K at zero albedo. This does not establish a surface temperature, atmosphere or habitability.

![A common trajectory fitted to 26 short crossing windows](cmstack.png)

In seven 2024 visits the [predicted changing durations](CMSTRETCH.md) fit better than one common duration. Two fixed durations, one for each star, are competitive. This test reuses observations.

## What could still be wrong?

A [model of correlated variability](CMNOISE.md) still favors the forecast in 14 of 14 later intervals but leaves both intervals in sector 26 unexplained. Outliers have a large effect on the comparison dates.

* **Timing.** All 12 simpler fits [miss sector 26](CMQUIET.md) when it is excluded from fitting. [Timing 594 stellar eclipses](CMSTELLAR.md) changes that prediction by seconds. The [duration test](CMTEMPO.md) is mixed. A weak dip [within a stellar eclipse](CMRISE.md) fails its comparison with other eclipses. Omitting a [bright pulse](CM26.md) helps, but the result depends on the exclusion window. [Early long crossings](CMLONG.md) and [sensitivity to omissions](CMLEAVE.md) remain serious concerns.
* **Mass.** [Timing 531 eclipses](CMTHREE.md) shows no positive gravitational signal. The data disfavor a very massive object on this path under the model assumptions. [Spectra on 29 nights](CMVELOCITY.md) show no convincing wobble. Neither test can establish the mass of a small planet.
* **Source.** The deficit appears [close to the binary](CMPIXEL.md) and [moves approximately with it](CMROUTE.md). [Earlier images](CMBACK.md) weaken the case for a bright stationary background star. A co-moving blend, stellar activity or instrumental effects at the binary remain possible.
* **Variability.** The interval is close to 22 binary orbits. The dips persist after [removing repeating waves](CMECHO.md) and stand out on [other days at matching binary phases](CMPHASE.md). These checks do not cover every form of activity or instrumental correlation.
* **Detector.** [Other stars on the detector](CMCONTROL.md) show some coincident dips, especially in sector 79. All 28 short dips remain positive after subtracting a simultaneous comparison. Two comparison stars have unusually frequent lows. A [fresh set of 12 closer stars](CMCLOSER.md) shows no significant effect in three prespecified tests.
* **Selection.** The comparison against 32,768 shifted maxima concerns the specified trial bank. It is not a project-wide false-alarm probability. The [catalog check](CMCATALOG.md) did not reveal this period but cannot prove priority.
* **Independence.** [Faster TESS measurements](CMFAST.md) reuse exposures. [Gaia and CHEOPS](CMOTHER.md), [ZTF](CMGROUND.md), [SuperWASP](CMWASP.md) and [earlier ground observations](CMHISTORY.md) do not provide useful confirmation. Two Gaia measurements near the predictions of eight simpler trajectories show ordinary brightness, with considerable stellar scatter. An independent telescope recording both events with the predicted spacing would materially change the evidence.

Original TESS observations are available from [MAST](https://archive.stsci.edu/). The linked reports contain file names, assumptions, results and rerun instructions.
