# No joint signal from the two CHEOPS searches

**Neither test produced a passing dimming.** The two analyses use many of the same observations, and the original timing tests lose sensitivity to small planets and drifting clocks. Neither test measures the probability that a star has another companion.

![Agreement between TESS and CHEOPS for the two timing experiments](visitresults.png)

Only trials with three or more usable events on each instrument and two TESS sectors are plotted. Each score uses the weaker of two brightness estimates on that telescope. The dashed lines are minimum scores. Additional event counts, deletion tests and shifted comparisons are required. The high orange triangle on the left is the [TOI-431 timing artifact](LAG431.md).

## One sixth of an orbit ahead or behind

Of the [34 timing predictions](TROJANS.md), 26 have sufficient coverage. The [222 CHEOPS visits](trojanfiles_cheops.csv) have 227,911 zero-event exposures before further masks. The [77 TESS sectors](trojanfiles_tess.csv) have 1,233,903 usable samples before transit masks. The [event table](trojanevents.csv) contains 224 CHEOPS and 3,053 TESS fits.

The [scores at fixed offsets](trojantest.csv) include both signs. No trial cleared the basic gates. The strongest joint **dimming** with adequate coverage is the trailing offset of K2-138 b. Its weaker instrument scores just 0.34. In 8,151 of 8,192 [shifted surveys](trojanmax.csv) the joint maximum is at least that high. The 409th-largest shifted joint maximum is 2.007.

### How much could we have seen?

* Unmask each of the [21 known planets](trojanknown.csv) in turn and test its catalog timing on TESS. Fifteen reach 3.5 in both flux products. This is a timing and photometry check on one telescope.
* For each eligible forecast [add a box](trojaninject.csv) at the fixed period, phase and duration, one hypothesis at a time. Reduce the flux by the same fraction in both telescopes. Recompute the normalizations, measurements and statistics. Use the original survey cutoff for these individual tests. A 200 ppm box clears the criteria in 9 of 26 trials, a 500 ppm box in 12, and a 1,500 ppm box in 16. These checks condition on the actual noise at those dates. Limited visit coverage and including a dip in the comparison grid can blunt even a large signal.

## Free periods on five stars

All [50 forecasts](VISITS.md) have at least three events in two or more TESS sectors. Across [1,223 TESS windows](visitwindows.csv) the [highest dimming score](visittest.csv) is 1.91, at 5.05642 days on HD 209458. The best brightening is 1.02, at 4.91173 days on WASP-76. The original minimum of 3.5 is unmet by either. For the strongest dip, 5,364 of [8,192 shifted maxima](visitmax.csv) reach or exceed its value.

## Reproduce

Run offline. The audit reads the signed event estimates and the six compressed arrays of paired instrument scores to check every co-orbital comparison. For the free-period search, check all selected CHEOPS and TESS event contributions against the saved clocks and count exceedances in the saved maximum table.

    python trojanaudit.py
    python visitcheck.py
    python visitresults.py

To reconstruct from the public products, follow the [CHEOPS and TESS retrieval instructions](TROJANS.md), then run the following from the script directory. Regenerating the free periods is optional for the TESS test. The archived periods are already in this checkout.

    python trojantest.py
    python trojanaudit.py
    python trojanpower.py
    python visithold.py
    python visitresults.py

The [separate free-period report](VISITS.md) gives the compiled CHEOPS scan commands. Mission and archive acknowledgments are in [the original design](TROJANS.md).
