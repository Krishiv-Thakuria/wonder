# A wider Kepler search, tested on 18 shallow planets

I expanded the [317-star search](DAWN.md) to periods of about **2.4 to 48 days**, using the same separate test dates. At the time of the extension only training data have been downloaded for the new sample. I also checked the method on other systems whose planets are already known.

## Hide the signal from the algorithm

In the older [Kepler comparison sample](SUNRISE.md) with at least 12 available quarters, take the shallowest named planets, one per field, with positive catalog density and periods between 2.5 and 46 days. Stop at 18 stars. Supply stellar density and mask all other listed planets. Omit the hidden planet from the masks and period exclusions. These are development controls on archival data.

* [Training](raycontrols.csv) recovers the right period and phase in the first four dip predictions for **17/18**, including 16 at rank one. The algorithm misses Kepler-90 i. A match requires period agreement within 0.08% and the predicted center near the middle of the observations within one catalog duration.
* [Separate dates](rayheldctrl.csv) recover **10/18** under the full criteria including the penalty for both searches. A strong training score alone can be misleading.
* **Three additional passes.** For Kepler-338 e and Kepler-403 b, there is also apparent brightening roughly one duration away at the same period. For Kepler-402 b a second passing dip has 1.499994 times the catalog period and nearly the same central phase. [Restoring the hidden masks](rayremove.csv) removes usable coverage or drops the score below 1.6 for all three. In these tables −1000000 indicates inadequate coverage.

## Search and verification rules

1. Use the same time split and raw and corrected light curves as the [short-period test](DAWN.md). In each quarter center the local residuals and compute sums over odd-length windows. Estimate a central duration from the period and stellar density. Use a width of 3–19 Kepler long exposures, retaining at least 62% coverage. Scale by the observed scatter of that window length. Limit the contribution from any one window to five scale units.
2. [Fold these scores](phase109.cpp) across time using a period grid whose spacing accumulates 0.46 window of drift over the data span. Require seven usable events. For each sign retain the four highest distinct periods after excluding approximate integer ratios up to twelve with the catalog or earlier choices. The tolerance is 0.17%. On the training data refine phase, period and width near each prediction via the time-domain statistic.
3. Test on the same independent quarters, using the [same thresholds](DAWN.md) with the initial fold score in place of the Fourier score. Within each star compare to the best of both signs at all eight forecasts in 131,072 quarter shifts. Multiply the resulting corrected tail by 317 stars and by two period ranges. Require this final value at most 0.05 for a pass across both searches. The original per-search threshold remains visible in both sets of results. Check aliases and impact of known planets separately before claiming a candidate.

## Rerun

The first block downloads only the control fields. The second operates on group 1 of the new study (replace 1 with 2–5 for later groups). Save both sets of predictions before downloading the test quarters.

    c++ -O3 -std=c++17 phase109.cpp -o phase109
    python raysearch.py fetch
    python raysearch.py control
    python rayhold.py control
    python rayremove.py

    python dawnload.py 1 train
    python dawnfit.py 1
    python raysearch.py 1
    python dawnload.py 1 check
    python dawnhold.py 1
    python rayhold.py 1

Data from NASA Kepler via MAST and the [Lissauer et al. catalog](https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt).
