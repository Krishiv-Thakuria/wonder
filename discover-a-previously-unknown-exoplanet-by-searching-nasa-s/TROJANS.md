# Search one sixth of an orbit from a known planet

Could two transiting bodies share an orbit? A companion near a triangular Lagrange point can cross the star about one sixth of an orbital period ahead of or behind a known planet. That gives a prediction for a second telescope without adjusting the period or epoch in either light curve. The [TROY search](https://www.aanda.org/articles/aa/pdf/2024/09/aa50717-24.pdf#page=6) looked for such transits and [ExoEcho](https://arxiv.org/abs/2603.27215) tested constraints from transit timing. Earlier work must be checked before any novelty claim.

This is a limited test of small librations and nearly circular, nearly aligned orbits. A large libration, a changing orbit or an outdated transit time can produce a miss. Many systems in the selection may be dynamically unsuitable. The calculation alone is no evidence that a co-orbital body exists.

## Selection by sky position and dates

* Use the [NASA Exoplanet Archive composite table](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html) for known transiting planets with positive period, duration and available transit time. Of [4,735 entries](trojan_worlds.csv.gz), 427 match a [public CHEOPS observation](trojan_cheops.csv.gz) within 30 arcseconds. Keep only the latest photometric version per visit. This gives 5,633 distinct visits before matching.
* Let P, E and D be the orbital period, transit epoch and transit duration in days. Require P ≥ 11 D for separation from the primary. At E ± P/6 plus integer multiples of P require at least 1.05 D of nominal coverage on each side. Keep a side with four or more different cycles across at least three visits.
* The resulting [34 predictions](trojanplan.csv) involve 21 planets around 18 stars. There are [346 nominal opportunities](trojanslots.csv) across [222 visits](trojanvisits.csv) and [77 TESS two-minute sectors](trojantess.csv) listed through sector 109. Keep all opportunities, even if an earlier search included the star. Several stars have been observed in other tests. In particular K2-266 is in the [previous search](CHEOPS.md) and one 55 Cnc visit informed archive retrieval. Selection for this analysis uses metadata alone. The two missions provide different measurements but some observation dates can coincide.

SHA-256 of trojanplan.csv

    38486b9b0f263e35580fb0d0a384526703c681bddf214ae992b71cf1b8961157

## Fixed test

Use exactly the tabulated center and a box width of 0.70 D to focus on the inner part of each putative transit. Use [all confirmed transit schedules](trojanmasks.csv) at the same TIC. Mask within 0.68 of the corresponding duration of each primary and any possible circular secondary. For all trials use an inner half-width of 0.5 box widths and two reference intervals 0.7 to 1.7 box widths away.

1. On CHEOPS use the [previous fit and comparison grid](CHEOPS.md). Keep one usable event per visit and per cycle. For each visit fit with and without the first two harmonics of roll. Draw a valid alternative center per visit in each repetition. Large depth estimates on short visits need particular care.
2. On TESS keep good two-minute samples in both corrected and raw flux. Contrast each box with a line interpolated between the two sides. Require 60% of the expected samples per interval. Measure at two-minute grid times and use the nearest grid point to the predicted center. Standardize contrasts by the sector median and 1.4826 times their median absolute deviation. Clip to ±5 as for CHEOPS. Shift all times together by a uniform fraction of a period per sector in each repetition. Use shared random quantiles within a sector or visit across all trials on the same star.
3. For each instrument sum its signed values and divide by the square root of the usable count. Use the weaker of its two reductions. The joint score is the weaker of the two instrument scores. Require at least three events of the expected sign in both reductions on each instrument, observations on two or more TESS sectors, scores of at least 2 on each instrument and at least 1 on each after deleting the strongest contribution in each reduction. Also require the quadrature sum of the two positive instrument scores to be at least 4.
4. Compare against the maximum joint score across both signs of all 34 predictions in each of 8,192 repetitions. Include even low-coverage trials in the maximum. Use zero when no events are usable for an instrument. Require at most 408 shifted maxima at or above the joint score. Record all results. This comparison cannot control for every source of periodic changes at the same period as a known planet.
5. For any pass, check the complete brightness variation over an orbit, alternate background models, dilution, differences in timing and depth, local image residuals and other reports before interpreting a new signal. A rise is a comparison, never a planet detection. Test added signals to determine how much an absence of evidence means.

## Reproduce

    python trojanlist.py

To retrieve new snapshots in a separate checkout, use the commands below. The first downloads CHEOPS metadata and a TOI catalog. The second retrieves TESS filenames only. No shell script from the archive is executed. Catalog revisions may change membership. Use the committed snapshot for the actual experiment.

    python cheopssample.py --fetch
    python files109.py
    python trojanlist.py --fetch --pack --tess

To retrieve only the measurements selected above, run in a fresh copy of this directory.

    python trojanfetch.py cheops
    python trojanfetch.py tess

Data courtesy of the [CHEOPS mission and its observers](https://cheops.space.unibe.ch/fr/science/using-cheops-public-data), [DACE](https://dace.unige.ch/), NASA's TESS mission, [MAST](https://archive.stsci.edu/), and the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/).
