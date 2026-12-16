# Can one trajectory accommodate the earlier CM Draconis visits?

Yes, within the fitted sample. **It still needs to predict them reliably.** A common forward trajectory around the two stars now improves the fit in both problematic sector 26 windows. This required refitting the full orbit, including those measurements. Preliminary checks omitting entire visits show that some of the fitted trajectories can fail badly when extrapolated. These fits do not erase [the earlier miss](CMLONG.md) or supersede [the separately forecast sector 56 pair](CMRESERVE.md).

## Physical interpretation under the transit hypothesis

I used 32 windows spanning 17 visits with two-minute exposures. No visit has its own timing or depth adjustment. The [four leading forward solutions](cmjointbest.csv) give a radius of **1.47 to 1.49 Earth radii** and a mean conjunction spacing of **27.9331 to 27.9332 days**. These are variations among fits of the same data. They do not measure uncertainty. Neither a planet nor the direction of motion has been established.

The solution using raw aperture flux and six neighboring stellar cycles places the object near the edge of one star in 2019. The earliest crossing of that star passes just outside its center-to-limb radius, allowing only part of the proposed object to overlap. Its projected path then moves closer to the stellar center in 2022. The [predicted depths and durations](cmjointdates.csv) change with the geometry. This helps accommodate the faint or absent early dips without changing the object’s radius. The inferred inclination depends on how I remove stellar variations.

| Measurement | Forward gain | Reverse gain | Favorable windows, forward | Sector 26 gains, forward |
|---|---:|---:|---:|---:|
| Aperture with neighboring cycles | 638 | 507 | 30 of 32 | +23, +8 |
| Aperture with local line | 576 | 515 | 27 of 32 | +15, +3 |
| Corrected with neighboring cycles | 629 | 505 | 30 of 32 | +20, +17 |
| Corrected with local line | 562 | 502 | 28 of 32 | +9, +5 |

Gains compare robust fits with and without the predicted loss, each with a line in each window. These windows are wider than those in the [short-pair fit](CMORBIT.md), and include sector 56. I started from each published short-pair solution and tried six period seeds including several motivated by [the time-shift diagnostic](CMOFFSET.md). The broad windows can be affected by stellar variability. No probability follows from the gain.

Outside the 32 windows, the [coverage check](cmjointoutside.csv) found no other predicted drops above 100 ppm at the two-minute sample centers away from stellar eclipses. In sector 15, a previously examined visit with sparse half-hour data excluded from fitting, the two aperture windows improved by only +0.2 and +2.2 for the first solution. All four gave small positive values. This is weak agreement.

## A prediction in the excluded eclipse margin

Sector 26 may show a third dimming just after the primary eclipse. These timestamps were excluded from the trajectory fit. The light curve was already downloaded and used in prior work including a stellar eclipse template. This is an internal check. I am freezing [this procedure](cmwing.py) before measuring this specific interval.

* Score only 43 to 56 minutes after primary eclipse center BTJD 2011.364502365, approximately BTJD 2011.39436 to 2011.40339. The first solution predicts the end of the star 1 crossing here. Leave the stellar eclipse itself out.
* Fix the raw six-cycle solution for both channels. Fit a local line to −115 to −43 and +66 to +115 minutes in each channel, discarding excursions above 5,500 ppm in absolute value at each refinement. Compare the line alone against the same line with the fixed, exposure-averaged drop. Use a common 1,200 ppm scale for the robust loss.
* Shift this schedule by each whole binary period within the same visit. Require at least five core samples and both baselines. Pass only if both mean drops and gains are positive and the smaller gain ranks in the top two of at least twelve usable dates. This small comparison cannot establish independent confirmation.

## Reproduce

Compile and obtain the files as in [the timing analysis](CMOFFSET.md). Then run the commands below. The summary alone can be checked with the shared tables after compilation by omitting the loop and the measure flag.

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    for k in sap pdc; do for w in 6 0; do python cmjoint.py "$k" "$w"; done; done
    python cmjointcheck.py --measure

For the eclipse-margin check use the published tables, compiled library and sector 26 two-minute photometry with the next command.

    python cmwing.py
