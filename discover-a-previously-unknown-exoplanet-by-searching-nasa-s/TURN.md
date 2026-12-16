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

## Complete forecasts before retrieving the comparison data

Of 53 systems, 51 have enough quarters. I used 548 training files with 1,871,730 measurements before additional cuts. The other 295 eligible files remain separate. The first ten sets of forecasts and their injection rows reproduce the [earlier release](https://github.com/Krishiv-Thakuria/wonder/tree/483cc1ad70f87c269d0180c17d30d95f5cfdef62/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) byte for byte. KIC 6462863 and 4851530 lack twelve quarters. Two more lack an early range.

| Time range | Forecasts | Dips meeting training cuts | Brightenings meeting training cuts |
|---|---:|---:|---:|
| Early | 294 | 56 | 89 |
| Middle | 306 | 81 | 111 |
| Late | 306 | 64 | 109 |
| Whole | 306 | 97 | 115 |
| Total | 1,212 | 298 | 424 |

[All forecasts](turnpred.csv) · [Training measurements index](turntrain.csv) · [Quarter assignments](turnindex.csv) · [Catalog comparisons](turncross.csv) · [Injected signals](turnplant.csv)

None of the eligible predictions lie within 0.17% of a comparison catalog period or match more than half the forecast centers by the approximate overlap rule. This initial screen includes 563 pipeline entries across four releases and does not establish novelty.

On the 50 injections with forecasts in both ranges, targeting the intended half recovered 29 compared with 20 over all dates. The comparison at 130 ppm was 12 versus 8 of 27, and at 300 ppm it was 17 versus 12 of 23. The half search recovered every whole-span recovery. These are hits among the three dimming proposals before the score and comparison cuts.

**Kepler-136** is an especially strong warning. Its whole-span predictions of both signs cluster at six, seven and ten cycles of a [4.104-hour oscillation](turn136shape.csv). Removing the oscillation using the [same training-only procedure](turn136train.csv) as Kepler-414 changes the dimming scores from 39.09, 35.38 and 30.57 to −7.82, −8.07 and −4.66. The [nearest catalog binary](turn136eb.csv) is 609 arcseconds away. The reversals suggest the one-wave subtraction overcorrects or leaves other structure. Retain these predictions and the original thresholds. Run `python turn414.py --136` before the comparison and add `--check` afterward to apply the trained coefficients.

## What happened on the other dates

**No new candidate survived.** The [published forecasts](https://github.com/Krishiv-Thakuria/wonder/tree/cc225fb979a112748c18ac2703623e2bd3fac1fb/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) yielded three passing dimmings and three passing brightening controls. Every pass is on one of the two stars flagged for rapid variability before the comparison. There were 935,570 measurements in 295 files before cuts. Training and comparison checksums were disjoint. Direct calculations reproduced the scores' correlation terms at the trial timings.

[Comparison files](turncheck.csv) · [All 1,212 outcomes](turnheld.csv) · [Individual quarters](turnparts.csv)

| Star | Sign | Search interval | Days | Adjusted tail | Score | Frozen wave removed | Quarter fit removed |
|---|---|---|---:|---:|---:|---:|---:|
| Kepler-136 | Dip | Whole | 1.026034 | 0.000404 | 25.13 | −6.16 | 1.49 |
| Kepler-136 | Dip | Late | 1.026042 | 0.0142 | 21.90 | 2.00 | 1.29 |
| Kepler-136 | Dip | Whole | 1.197036 | 0.0485 | 21.20 | −9.62 | −1.67 |
| Kepler-136 | Brightening | Whole | 1.026034 | 0.00162 | 23.22 | −8.82 | −0.62 |
| Kepler-136 | Brightening | Whole | 1.197036 | 0.00202 | 23.02 | −7.07 | 0.61 |
| Kepler-414 | Brightening | Whole | 1.864426 | 0.00930 | 20.03 | 14.89 | −0.44 |

The training wave already explains much of the [Kepler-136 result](turn136check.csv), though it can overcorrect. It does much less for [Kepler-414](turn414check.csv). I then allowed the strength and phase of the same oscillation to differ between quarters. I excluded all measurements within 1.6 transit widths of each center while fitting that wave. All six scores then fell below 1.7 in absolute value. For the first whole-span dimming on Kepler-414 the wave amplitude in corrected light ranges from 18 to 252 ppm. It is at least 210 ppm in quarters 0, 4, 8, 12 and 16. The regular change merits a source check before interpreting the wave itself.

[Diagnostic scores](turnwave.csv) · [Coefficients by quarter](turnwaveparts.csv) · [Recalculation](turnwave.py)

The quarter fit is a post-comparison diagnostic. The quoted tails above are from the unchanged survey. A coherent brightness oscillation can be very unlikely under independent phase randomization in each quarter and still mimic a transit in this test.

**Kepler-221.** The 22.17291-day prediction that had dimming in all nine training quarters gave a score of −1.41, with only one of five comparison quarters positive in both channels. The [local event fits](turn221check.csv) using lines give four of 16 dimmings in both channels. KIC 9963524's different 21.77845-day forecast reached 3.33 but has adjusted tail 1.0.

    python turn414.py --check
    python turn414.py --136 --check
    python turnwave.py
