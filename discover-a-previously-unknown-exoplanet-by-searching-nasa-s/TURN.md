# Looking for a transit that starts or ends during Kepler

A small tilt can move the path of a grazing planet off its star. [Kepler duration measurements](https://arxiv.org/abs/2105.04318) motivate looking for changes in geometry. A planet need only be visible during part of the observations to produce repeated transits. The search uses four time ranges. A detection in one range is not itself evidence for orbital precession.

## Sample and separation of the observations

I selected [53 stars](turnfields.csv) with [140 catalog signals](turnmask.csv) from the [Lissauer et al. catalog](https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt). These are additional systems outside the earlier comparison samples listed in [turnlist.py](turnlist.py). Each has multiple objects with positive dispositions in the first two catalog status fields and at least one timing flag. The selection uses the first digit after t differing from 0 or a final digit of 8 or 9. Strong interactions can make a simple search especially vulnerable to residuals from known planets. Some timing flags can be spurious.

For every star with at least twelve available long-cadence quarters, set aside the second, fifth, eighth and so on in date order. The flux search gets only the remaining files. Catalogs may already use the whole mission. Mask predicted transits and also [10,764 reported transit times](turntimes.csv) for 113 catalog objects from [Holczer et al.](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J%2FApJS%2F225%2F9). These external times only exclude exposures. Broaden the exclusions for flagged objects where timings are missing.

## Fixed search and evaluation

1. Form [local residuals](sunrise.py) from both corrected and aperture brightness with an iterative Gaussian baseline. Limit extreme values. Use [standardized windows](raysearch.py) of one to nine exposures depending on stellar density and period. Target short durations near half of a central circular transit.
2. [Search](turnsearch.py) quarters 0–8, 4–13, 9–17, and 0–17 separately, requiring four usable training quarters in a range. Fold 0.95–24 days with eight contributing events required. For each range keep the top three dimmings and brightenings separated from catalog and selected periods in the same list, including approximate integer ratios through twelve. Fit small adjustments to period, epoch and width on training quarters only.
3. Use an [exposure-integrated box with two local reference intervals](suncheck.py). Take the weaker of the two channel scores and cap it at 1.6 above the weakest score after omitting a quarter. Require coarse training score ≥5.2, refined training score ≥4.25, three contributing training quarters and both channels in the expected direction in at least 65% of contributing quarters.
4. [Test](turnjudge.py) the same timing, width, sign and quarter range on the other files. Require comparison score ≥4.25, at least two contributing quarters and 65% sign agreement. Rotate phase by a random fraction per quarter, shared by all forecasts on that star. For each of 131,072 draws take the maximum across all its forecasts including brightening controls. Require a plus-one upper tail multiplied by 53 ≤0.05. This correction is specific to this search and relies on the phase-shift assumption.
5. Compare with [four automated detection releases](turntce.csv), [KOIs](turnkois.csv) and [nearby confirmed planets](turnplanets.csv) from the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/). Period and approximate overlap are screening aids. Inspect the actual event, source location, artifacts and prior literature before treating any pass as a candidate.

## Sensitivity experiment

[Insert a synthetic transit](turnplant.py) in a copy of each training series before detrending. Alternate earlier and later visibility according to sample order. Change the projected distance at closest approach by 0.00042 stellar radii per day through a grazing configuration at BKJD 850. Use a circular speed from stellar density, linear limb darkening, a straight-edge approximation at contact and nine exposure samples. The squared radius ratios are 130 and 300 parts per million. These are deliberate tests of a large geometry change. The sample does not represent a predicted planet population.

Compare the three leading dimmings for the intended half with the three from the full baseline. Require less than one nominal central duration of period drift in 700 days and agreement within 0.55 central duration at a reference time in that half. Count only stars where both searches ran.

## Rerun

    python turnlist.py plan --fetch
    python turntimes.py
    python turncat.py --gather
    python turnlist.py train
    c++ -O3 -std=c++17 phase109.cpp -o phase109
    python turnsearch.py
    python turnplant.py
    python turncat.py
    python turnjudge.py
    python turnlocal.py train

Save the forecasts before requesting the reserved quarters. Use a fresh directory for the two search caches if changing any input.

    python turnlist.py check
    python turnjudge.py --measure
    python turnlocal.py check

The [Kepler-221 comparison](turnlocal.py) is exploratory, prompted by training scores. Use the score and thresholds above for the survey decision.

## Initial training examples

The first ten stars have [240 forecasts](turnfirst.csv). On the [artificial signals](turnfirstplant.csv), the intended half recovered seven of ten compared with four of ten using all dates. All four successes with the full span were also recovered in the intended half. The split search has an advantage in this comparison because the intended half is known. These ten cases are a progress check.

**Kepler-221** has a forecast of 22.17291 days, epoch BKJD 844.58170, width 3.14 hours. The training score is 8.93, with positive dimming in all nine usable quarters in both channels. Re-examining [24 individual events](turn221train.csv) with straight local trends, 17 show dimming in both channels. The weighted mean losses are 111 and 93 ppm. With quadratic trends only 15 events dim in both channels and the estimated losses fall to 51 and 53 ppm. The sensitivity to the trend and the presence of four known planets warrant caution. These data were used to select the period. No comparison brightness has been requested for this test.

**Kepler-414** shows why a convincing repeated dip can be misleading. All six whole-mission forecasts land within 0.0002 cycles of multiples of a [4.47-hour wave](turn414shape.csv), including three brightenings. For each forecast I fitted one wave on training data while excluding 1.6 transit widths on each side of every predicted center. Its frequency starts from the highest corrected-light Lomb–Scargle peak from 0.05 to 23.9 cycles per day. Here are the [training scores](turn414train.csv) before and after subtraction, in the same order as the dimming forecasts.

| Period in wave cycles | Before | After |
|---|---:|---:|
| 8 | 9.97 | 2.86 |
| 13 | 13.51 | 1.59 |
| 6 | 10.53 | 2.65 |

The nearest of 2,894 entries with positions in the [Kepler binary catalog](https://keplerebs.villanova.edu/) is [334 arcseconds away](turn414eb.csv) and has a different period. The origin of the wave is unresolved. Keep all original forecasts in the survey and apply these stored sine and cosine coefficients separately as a diagnostic. Run [turn414.py](turn414.py) before inspecting comparison dates, then repeat with `--check` after the comparison measurements.
