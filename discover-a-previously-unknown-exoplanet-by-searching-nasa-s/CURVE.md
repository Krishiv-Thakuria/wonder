# A steady rise can look like a dip after smoothing

Strong long-period signals in the first group of [Kepler training fields](RAY.md) turned out to be sensitive to the estimated baseline. Near a gap the average can be pulled toward one side. A steady increase in brightness can then appear to start below the expected level. In this example the effect exceeds 1,000 parts per million.

![Kepler-1524 on the edge of a gap](curvegaps.png)

I tried a third search using a local cubic polynomial. In each window I solve for the four coefficients of brightness versus time in cadence units, weighting exposures with a Gaussian of standard deviation 12 cadences and fitting each reduction separately. I require observations on both sides, downweight outliers by excluding large residuals from two further estimates, then retain the final residuals for the period search. A synthetic cubic with small oscillations and two gaps yields a maximum absolute residual below 0.002 ppm.

### What changed

* Re-evaluating [five strong predictions](curvegaps.csv) on the same training quarters at fixed period, duration and phase reduces their scores from 12.2–15.7 to −0.2–1.9. The example above is Kepler-1524, where the 37.315-day prediction falls from 12.4 to 1.9. This sensitivity check was motivated by the training data, so it is exploratory.
* [Hidden controls](curvecontrols.csv) recover 17/18 in the top four again. On [separate dates](curveheldctrl.csv), nine pass the full criteria after applying the same three-search penalty to both long-period methods. The cubic search also passes four brightenings, each at the period of the hidden planet. [Reinstating those masks](curveremove.csv) removes usable coverage for three and gives −0.30 for the fourth. The initial search already illustrates why inverted peaks must be checked for residuals from other transits.

### Before opening the first test quarter

Keep all three forecast tables separate. Apply each model to the independently reserved dates and retain the original thresholds for comparison. For an overall pass, multiply each within-search adjusted tail (already accounting for all 317 stars) by three and require a value at most 0.05, with all the other [original criteria](DAWN.md) still required. The [longer-period search](RAY.md) and the local cubic version use the same period grid and test. Even a pass must survive astrophysical and data-quality checks. This penalty covers these three searches in this sample.

Recreate the plot offline from [the measurements](curvezoom.csv) with `python curvegaps.py --plot`. From a clean checkout run the controls and the first set of predictions as follows. The comparison stage follows publication of all three forecast tables. Substitute group numbers 2 to 5 for subsequent fields.

    c++ -O3 -std=c++17 phase109.cpp -o phase109
    python raysearch.py fetch
    python raycurve.py control
    python curvehold.py control
    python dawnload.py 1 train
    python dawnfit.py 1
    python raysearch.py 1
    python raycurve.py 1
    python curvegaps.py

    python dawnload.py 1 check
    python dawnhold.py 1
    python rayhold.py 1
    python curvehold.py 1
