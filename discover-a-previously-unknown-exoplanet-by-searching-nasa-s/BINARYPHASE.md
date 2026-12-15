# Does the dip survive comparison with other orbits of the two stars?

**The revised search still finds the two known planets.** It removes the 45-day [eclipse artifact](SKIPPED.md) by demanding measurements near the predicted center. It also gives less weight to brightness changes that occur at the same point in every binary orbit. This is a calibration on familiar stars. The survey's 61 test sets remain unopened.

![Changes in the previously measured dips and sensitivity at injected clocks](phaseplot.png)

## What changed

The [first scan](MOVING.md) compares brightness inside a window with the brightness on each side. It can join observations across a large gap in actual time. The [new fit](cbshape.cpp) uses a trapezoid in the coordinate of the moving star and a local quadratic trend in actual telescope time. A valid crossing has at least three measurements inside it, including observations before and after the midpoint and one within approximately 35 minutes. This last check uses the local derivative of the coordinate transformation. I also increased the eclipse masks.

[The second step](cbphase.py) compares each score with measurements at the same phase of the binary. Compute a median and scatter per projected phase bin of about 29 minutes, with at least six samples. Subtract the median, divide by the larger of the local scatter and one, then rescale and clip. Compute this reference separately on training and test dates. A planet locked to a single binary phase can be attenuated.

## Calibration

Five training fields were examined closely during development. I used the first forecast on each field, keeping its timing and width fixed even when the revised search would prefer a different width. [Fixed trials and revised winners](phasechange.csv) preserve both stages.

| Original timing | First score | New fit before phase correction | With phase correction |
|---|---:|---:|---:|
| Kepler-47 b | 11.11 | 7.37 | 7.26 |
| Kepler-38 b | 13.21 | 9.47 | 9.23 |
| KIC 4245897 | 21.79 | No data at center | No data at center |
| KIC 5597970 | 13.64 | 0.60 | 0.19 |
| KIC 2860594 | 16.28 | −0.54 | −0.48 |

The change in local fitting and coverage matters more than subtracting a repeated signal in these examples. The new scan can also select a dip that appears **only after** phase subtraction. For example, KIC 2860594 has a new peak near five binary cycles with scores −7.77 before and +8.03 after subtraction. This calls for additional scrutiny.

With free timing and width, [the six control fields](phasecontroltest.csv) yield 45 predictions. Two dips pass both threshold comparisons, with no passing rise. The 48.02019-day prediction on Kepler-47 b gives 16/16 positive training crossings and 7/7 in separate quarters, score 7.68 on the latter. Kepler-38 b gives 7/7 and 3/3 at 103.72379 days, score 3.62. Both are known controls. The period cap excludes the actual planets in Kepler-16 and Kepler-453.

## Adding a synthetic planet to each training set

The [619 training files](cbfiles_train.csv) for 61 systems contain 2,051,326 clean samples before eclipse masking. For each system choose one period and epoch at random, reproducibly, and a width and speed from the grid. Put the same trapezoidal loss into both flux series at each predicted crossing and recompute the profiles. Keep all dates fixed across depths, including zero. Score the **supplied timing** with the nearest projected time bin. These tests measure sensitivity conditional on knowing where to look. They do not include the cost of searching for a period, pixel-level dilution, eccentricity, or a change in inclination.

[53 fields](phaseinject.csv) have six usable events in three or more quarters. At added depths of 0, 500, 1,000 and 2,000 ppm, respectively 0, 39, 47 and 48 reach a score of six and exceed all 512 shifted comparisons on their field. The score cutoff is descriptive. None of the artificial events enter the survey.

## Second search on the same 61 systems

Search 3.6 to 9.5 binary periods, capped at 155 days. Use projected widths 0.14, 0.22 and 0.34 days and six speed ratios between 0.30 and 0.825. Keep up to four distinct period peaks per sign as in the first search, using moving paths only. Keep all three development fields with suspicious peaks in the comparison. Freeze both tables before downloading test quarters. Apply the [original test](MOVING.md) separately, then also take the maximum over both versions and signs at each matching shift index for a joint screen. Any follow-up must examine the actual measurements, possible aliases and whether a stellar eclipse can explain the peak.

## Reproduction

Audit the calibration and check the new code offline.

    c++ -O3 -std=c++17 cbshape.cpp -o cbshape
    python cbphasetest.py
    python cbaudit.py --controls --phase
    python phasechange.py
    python phaseinject.py
    python phaseplot.py

For the underlying exposures, begin with a clean checkout. Fetch and process the six control fields as in [the first pilot](MOVING.md), then run

    python phasefields.py --controls
    python cbtest.py --controls --phase --train
    python cbtest.py --controls --phase
    python -c 'from beatfetch import run; run("train",fields="cbstars.csv",prefix="cbfiles_")' --cloud
    python phaseinject.py --measure
    python cbscan.py
    python phasefields.py
    python phasechange.py --measure
