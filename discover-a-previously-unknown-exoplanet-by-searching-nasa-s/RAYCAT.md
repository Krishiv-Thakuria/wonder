# Periods missing from the initial Kepler masks

Before opening the comparison quarters I checked the [317 targets](DAWN.md) against additional [NASA Exoplanet Archive tables](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html). The original selection used a research catalog. It misses some discoveries made later and can omit planets detected by other methods.

* [747 Kepler objects of interest](raykois.csv) in the cumulative list, matched by Kepler ID.
* [2,787 threshold crossing rows](raytces.csv) in the four Kepler releases from Q1–12 through DR25. Multiple deliveries can report the same signal. These are automated detections of varied reliability.
* [605 confirmed planet rows](rayplanets.csv) in the default solutions within 30 arcseconds of 295 of the catalog positions. These are positional neighbors. A match to a field need not be a transit on that star.

[Seven periods](rayextra.csv) differ by over 0.2% from every initial mask for the field. Kepler-1078 b is 26.5 arcseconds from the reference coordinates in that field. Of the others, two particularly relevant cases are Kepler-879 c and [Kepler-158 d](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-158%20d), both listed with discovery year 2024 and periods below one day.

## Does a period ratio explain the prediction?

In the first group's **training data** the leading short dip on Kepler-158 repeats after 1.0751168 days, almost exactly five thirds of the known 0.645088-day planet. I compared all predicted centers between BKJD 130 and 1591 without regard to data gaps. The windows overlap when centers are separated by less than half the sum of their durations plus half a Kepler long exposure. Of 1,358 predicted centers, 453 overlap the published times. This is a schedule comparison, not a count of actual observations.

[Masking the known transits](ray158.csv) reduces the time-domain score from 4.56 to 4.04. Some signal remains even after masking these times. The original harmonic score of 5.33 already misses the 5.5 requirement. No new planet claim. All original predictions remain in the comparison. The per-group screen records the closest period and the strongest mutual overlap, which can point to different objects. Missing midtimes or durations yield no overlap test.

    python raycross.py extra

To refresh the catalogs, run raycatalog.py in a new working directory with a copy of dawnplan.csv. For the example and cross-checks use the published group one training and prediction tables, or regenerate them using [these steps](CURVE.md).

    python raycross.py example
    python raycross.py 1

The comparison should also consider nearby eclipsing stars, other research catalogs, the literature and signals with variable transit times. No absence from these tables proves novelty.
