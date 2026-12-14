# Can K2 predict a transit in TESS years later?

A telescope can repeat its own errors. If a small object passes in front of its star at regular intervals, even a different spacecraft should see the star dim on the predicted dates. The long gap also creates a challenge. A few seconds of error in each orbit accumulate into hours after enough revolutions.

## Sample and test design

These choices precede the K2 period search and any download of the selected TESS light curves. The K2 downloads have begun. This is a new experiment separate from the [60-star TESS-only split](SPLIT109.md).

* From the [NASA K2 planets and candidates catalog](https://exoplanetarchive.ipac.caltech.edu/), select stars with a confirmed planet or candidate and at least two campaigns among 5, 6, 16, 17 and 18. Require at least two TESS two-minute sectors, a catalog radius between 0.12 and 1.65 solar radii, TESS magnitude below 15.2 and at least one transit to mask. Use the catalog's EPIC to TIC association, check image header identities and report any large coordinate disagreements. Omit targets on the previous project lists. The [fixed manifest](twohosts.csv) contains 126 systems, 284 K2 campaign files and 540 distinct TESS files. None of the latter filenames appeared among the project's existing downloads. Catalog information is used to mask earlier reports, so the selection is not blind to the existence of known candidates.
* Search the [K2 long-cadence archive](https://archive.stsci.edu/k2/download_options.html) alone. Mask reported transit windows and exclude known periods and nearby low-order ratios. Compare pipeline-corrected flux and a separate reduction of the raw aperture brightness using telescope pointing. Search 0.82 to 22 days with durations based on stellar size and mass. Require signal of the same sign in at least two campaigns with two or more measured events each. Save up to eight distinct trial periods per sign per host. Include brightenings to expose false positives. A dip with multiple possible orbital cycle counts can yield several predictions.
* Publish the K2 predictions and code before fetching any TESS flux in this sample. Fix all periods, epochs, widths and rankings at that point. Do not use the TESS results to choose timing corrections. Check the first prediction of each sign per star as one family, and all predictions of both signs as another.
* On TESS, use the lower signed score across raw and corrected brightness, with at least four usable windows from at least two sectors, three in the expected direction in both series, and a score of at least three with at least two remaining if the strongest individual event in each series is dropped. Compare against 8,192 simulations using time shifts held in common within a TESS sector. In each trial take the largest lower score in the family, counting both dips and brightenings even if coverage is poor. Flag a prediction only if at most 5 percent of maxima reach it after adding one to numerator and denominator. Only the leading prediction of either sign may qualify using the first family.
* No timing adjustment or retrospective fit will turn a failed test into a pass. Coherent stellar signals including eclipsing binaries can pass. A flagged event requires additional checks on source position, shape, eclipses, alternative periods, prior reports and stellar activity before any interpretation as a new planet. A null result only constrains this test.

## Reproduction

Run the offline check first. Download the K2 measurements with the second command. Repeat to retry failures. Files are saved in curves. To rebuild the sample with current catalogs, use the last three commands in a clean checkout. Live catalogs may change. Only manifest text is parsed. No downloaded shell code is executed.

    python audit_two.py
    python campaigns.py
    python catalogs.py
    python files109.py
    python twosky.py

## How the K2 search works

Use quality-zero exposures with measured pointing and both raw and corrected flux. Check the sky position within eight arcseconds. Convert BKJD to BTJD by subtracting 2167 days. Remove catalog windows and isolated gross outliers. For the second flux series use a slow running median, then estimate the pointing error in the residuals from the median of 28 neighbors in pointing and time. Exclude neighbors less than 0.4 day away. Subtract that estimate from raw flux. The two reductions share the same observations.

Evaluate local dimming against a line through two sidebands, at 15-minute increments. Standardize separately for each observing campaign, duration and flux product by median and robust scatter, clip to ±5 and average the two products. Use a grid spaced by 0.016 day divided by the total span in log period. Test two fractions of the expected central transit duration, including the exposure length in quadrature, rounded to six widths between one and six hours. Reject periods within 0.2 percent of selected multiples and fractions of catalog periods.

Fold each campaign separately with a common period and phase. Require at least six events overall and at least two campaigns with two events or more and a signed sum divided by square root of event count of at least 1.25. Rank by that same measure over all campaigns. Keep up to eight peaks of each sign per field with relative spacing of at least 0.001. Scores are rankings. The [first 31 fields](ROLL.md) reveal how large they can be for instrumental signals.

The test in testk2.py checks both signs against an independent NumPy fold on 11 periods. A separate synthetic star with noisy flux, missing data, stellar variability and pointing drift had a 460 ppm transit at 7.6312384 days. The largest dip score recovered 7.6312278 days. Its predicted center was within 12 minutes after 510 orbits. This single simulation checks the implementation. It does not measure completeness.

    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python testk2.py
    python campaigns.py
    python k2search.py
    python blindk2.py

The control search takes 35 stars in the sample with a single K2-named catalog entry and all their listed periods in range. Remove all period exclusions and masks, then run the same search. Only after ranking compare with the known periods and catalog transit times. These recovery controls have no role in ranking the search for additional planets.
