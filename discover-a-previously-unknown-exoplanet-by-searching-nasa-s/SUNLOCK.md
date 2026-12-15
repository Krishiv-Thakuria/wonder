# Short-period forecasts in 123 Kepler fields

The [initial experiment](SUNRISE.md) shows that combining harmonics recovers eleven known short-period planets. Now mask all positive-period entries from the input table. These stars were previously observed in other analyses. This release sets the timing predictions before evaluating this particular search on the excluded quarters.

* [Original masks](sunpredict.csv) give 491 dimmings and 491 brightenings. The highest four dip scores all belong to Kepler-88. The apparent periods of 2.183, 1.820, 1.559 and 1.365 days are near integer subdivisions of the known 10.95-day orbit. This planet has unusually large transit timing variations.
* I repeated the search on 75 fields, adding wider exclusions derived from [measured transit times](BEATS.md). Kepler-88's highest dimming score falls from 12.92 to 5.53. This implicates imperfect removal of the known transits. The [second search](suntiming.csv) adds 300 dips and 299 brightenings including overlapping forecasts. Some fields still have strong signals on both sides.
* Each search trial list keeps up to four distinct periods per sign from twelve initial peaks. Skip close integer ratios to known or already selected periods up to a factor of twelve. [Field list](sunfields.csv) · [Effect on leading peaks](sunchange.csv)

### Excluded quarters

Test each timing prediction without adjusting it. For a dip, require Fourier score at least 5.5, a time-domain score at least four on the search quarters, and at least four on the comparison quarters. Require at least two comparison quarters with information and at least three quarters in four positive in both brightness series. The same rules apply to brightenings with sign reversed. The time-domain statistic is the lesser of the two normalized brightness contrasts, capped at 1.6 above the worst contrast when omitting any quarter.

Try 65,536 independent phase rotations of the comparison quarters. Use the same random fraction of an orbit for all forecasts in a given field and quarter so closely related forecasts move together. Take the larger statistic over both signs, both searches and every period in each field. Require the empirical upper tail times 123 to be at most 0.05. These rotations test timing coherence conditional on the observations. Coherent stellar variability or errors of the spacecraft can also pass. Further source and catalog checks are essential.

All 1,581 predictions participate. Of these, 118 dips and 114 brightenings meet both training thresholds. The active test uses 511 previously excluded quarter files. The original observations were used in earlier studies with other search rules, so this comparison is retrospective.

    python sunrise.py --fetch --all
    python sunpredict.py
    python suntiming.py
    python sunhold.py
