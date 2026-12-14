# Additional dates for 40 more fields

Following the exploratory TOI-6257 timing comparison, try the spline and box measurement on other stars whose full-frame data have not been used in this test. All two-minute results already exist. This test holds their periods, widths and epochs fixed. It does not replace the earlier within-sample results.

## Before retrieving new full-frame observations

* Use the [MAST footprint lookup](https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=293.3231&dec=76.92156) at each star’s header coordinates. Take all sectors through 107 outside the respective two-minute [search lists](sector84.csv). The footprint can contain detector gaps. It does not imply a usable light curve.
* Exclude the six extension fields previously checked or specifically attempted for QLP in this work. They are TIC 278683844, 237204346, 317597583, 236817690, 229650439 and 293954617. Use all other stars with at least four nominal extra sectors. There are 537 potential files across 40 stars. The [predictions](reserve84.csv) are the first six dips and six rises per field from the two published broad searches, 480 in all.
* Retrieve available QLP light curves. Compare raw and corrected aperture flux with known sequences masked. Use cubic spline baselines, 30-minute bins, inverse scatter squared weights and sector-mean box comparisons. Keep the lower of the two scores for each prediction. Count common cycles covered by both products and recompute after dropping each sector in turn.
* For each of 4,096 trials, randomize evaluation times with a common fractional shift within each sector across stars, products and predictions. Record the highest score over both signs and **all** predictions on stars with at least three usable sectors. Apply no minimum event or dropout cut to the shifted maxima.
* Flag a prediction if it covers at least six cycles in at least three sectors, has a weaker score of at least three, stays at least two after dropping any one sector, and the fraction of shifted maxima reaching it is at most 0.05 with a plus-one adjustment. Treat positive and negative events symmetrically. This is a rule for investigation, without a claim of planet validation.

Use the archived predictions for this evaluation. To regenerate the list from the changing coverage service, run sector84.py and reserve84.py freeze in a separate copy with the two-minute files. The evaluation itself needs only the new full-frame files.

    python reserve84.py fetch
    python reserve84.py evaluate

## Outcome of the fixed test

**No prediction passed.** The [original plan and predictions](https://github.com/Krishiv-Thakuria/wonder/tree/68974f699629fc40371e0ac559c5caa692a02092/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) preceded retrieval. The [archive ledger](archive84.csv) accounts for every request. Of 537 possible files, 412 were available and 125 returned HTTP 404. One retrieved file was sparse and 12 from TIC 391903064 had too little data after masking. Four usable files belonged to fields with fewer than three usable sectors.

The final test used **395 full-frame light curves across 32 stars**. Eight stars had insufficient data, leaving 96 predictions unevaluated. Of the [384 evaluated predictions](outcome84.csv), 186 dips and 183 rises met both coverage cuts. None reached three in the weaker of the corrected and raw series.

| Highest of each sign | TIC | Period in days | Cycles | Sectors with coverage | Corrected | Raw | Worst after dropping one sector |
|---|---|---:|---:|---:|---:|---:|---:|
| Dip | 167415965 | 1.163847 | 250 | 13 | 1.87 | 1.98 | 1.10 |
| Rise | 167303382 | 20.339073 | 13 | 11 | 2.47 | 4.43 | 2.12 |

Across both signs the [4,096 shifted survey maxima](reference84.csv) had median 2.81 and 95th percentile 3.63. Every shifted survey reached the leading dip's score. The leading rise illustrates why checking both extractions matters.

The archived periods and epochs stayed fixed. This result rules out promotion under that test. Errors in the training periods can accumulate across years and reduce sensitivity to a real planet. TOI-1438 and TOI-6257 were excluded in advance and this outcome makes no direct measurement of either signal.

For a quick offline check with the standard Python library, compare every row with the frozen predictions, recalculate joint exceedance counts and verify the decision rules.

    python audit_reserve84.py
