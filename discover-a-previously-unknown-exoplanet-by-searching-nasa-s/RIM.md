# A second crossing outside a very short orbit

If the first planet crosses close to the middle of its star, a more distant planet sharing its orbital plane can still transit. I selected [128 new Kepler fields](rimhosts.csv) using the short orbit's published period and duration. No new planet is presumed. Catalog entries include candidates, and even one clear dip can be due to another star.

## What I selected

The [selection](rimselect.py) reads the [Kepler catalog of Lissauer et al.](https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt) with the checks in [chainlist.py](chainlist.py). I excluded the Kepler lists used for [inner companions](INSIDE.md), [multis](DAWN.md), [changing visibility](TURN.md), timing, orbital spacing and the earlier short list. Require a single entry with both leading status flags positive, no large timing flag under the prior rule, period above 0.46 and at most 5 days, depth below 2,800 ppm and duration between 0 and 15 hours. Also use the stellar limits in the code.

Compare the catalog duration to a central circular transit for the star's density with radius ratio approximated by the square root of the depth. Retain ratios from 0.85 to 1.13, treating values above one as central. This gives 171 fields. Select 128 by approximate sensitivity to another planet of fixed size at twice the period. Their median known period is 1.88 days and median estimated projected offset is 0.35 stellar radii. The estimates can be wrong due to eccentricity, dilution or stellar properties. The [archive check](rimcatalog.py) uses [128 cumulative entries](rimkois.csv), [97 nearby planet rows](rimplanets.csv) and [499 Kepler pipeline detections](rimtce.csv) from the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/).

## Decisions before opening the search data

1. Divide into four groups of 32. Require 13 or more long-cadence quarters. As in the [inward search](INSIDE.md), use quarters 1, 3 and 4 of each five in date order to search. Publish each group's predictions before retrieving quarters 2 and 5 to test them as two sets. The catalog can contain information from all dates.
2. [Mask the catalog transits](sunrise.py) and [search](rimscan.py) from 1.2 to 5 times their period, capped at 18 days. At each trial, scale the projected offset by the period ratio to the two-thirds power. Cap it at 0.82 stellar radii to allow departures from a common plane. Use the resulting circular crossing duration for that star. During coarse search, round to odd exposure counts and combine robust local averages in the two flux products. Require ten or more contributing cycles. Keep four separated dips and four brightenings. Allow integer ratios with the catalog period.
3. Refine the period and center using exposure-integrated boxes and flanking references. Recompute the predicted duration at every period, without optimizing it against the light curve. Both channels come from the same measurements. Use the weaker channel and limit the influence of any single quarter. Select a competing sinusoid outside each forecast's windows using the training data. Fit its amplitudes outside the windows in each quarter.
4. Apply the [same eligibility conditions](insidejudge.py) as in the inward search, including coarse score ≥5.2, refined ≥4.5, residual ≥3.5, at least five covered quarters and matching signs in both channels in at least 65% of covered quarters.
5. [Compare on withheld dates](rimjudge.py). Use the lesser of the pooled score and the weaker set's score plus two. Require ≥4.4, ≥3.5 after subtracting the wave, at least four covered quarters and 65% sign agreement. For 131,072 draws independently shift phase within every quarter, sharing the fractional rotation among all eight hypotheses in that quarter. Include both signs and ineligible periods in each maximum. Multiply the plus-one upper tail by 128 and require ≤0.05. This is a conditional noise comparison. Repeating stellar signals or a blend can pass. Check catalog coincidences separately.

## Reproduce

Use an empty directory, with the scripts on the Python path. Build phase109.cpp with C++17 and optimization as phase109. Run the selection with the catalog in lissauer.txt, or include --fetch. To use the stored predictions, the training and test commands retrieve separate products and record checksums. Run the following for group 1, changing the numeral for each additional group.

    python rimselect.py select --fetch
    python rimcatalog.py --gather
    python rimselect.py 1 train
    python rimscan.py 1
    python rimcatalog.py 1
    python rimselect.py 1 test
    python rimjudge.py 1

[The control procedure](rimcontrol.py) reuses the multi-planet data from DAWN in its working directory. Mask only the inner transit and look for the next known one. It uses the same train and test rules and matches forecasts to known timings only after scoring. The catalog lists and these archived measurements have been studied previously.
