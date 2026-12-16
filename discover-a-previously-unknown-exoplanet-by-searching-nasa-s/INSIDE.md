# Is there a smaller planet inside a Kepler single?

A star with one catalog entry can host other planets. I selected 256 such stars and set up two independent sets of dates to test new predictions. The search asks whether an object crosses the star more often than the known planet or candidate. A dip that repeats at the right time could still be a wave from a different source in the same aperture.

## Target list

The [selection](insideplan.py) uses the [Lissauer et al. Kepler catalog](https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt). It excludes fields in the timing, chain, earlier short-list, multiple-system and changing-visibility searches. Require a single entry, a pair of positive status flags, a period above 5 and at most 100 days, and no large timing flag under the rule used in [TURN](TURN.md). Require positive duration and a depth below 2,200 ppm. The rough planet radius, calculated directly from depth and stellar radius, must be below four Earth radii.

There are 734 eligible fields after additional stellar density, radius and magnitude cuts. For a fixed projected planet size, rank by inverse squared stellar radius times the square root of apparent flux. [The top 256](insideplan.csv) have median stellar radius 0.78 solar and median catalog period 14.51 days. A single entry here does not rule out other published companions. Compare each result with [cumulative KOIs](insidekois.csv), [nearby planets](insideplanets.csv) and [988 pipeline events](insidetce.csv) from four releases of the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/).

## Predictions and test

1. Require at least 13 Kepler long-cadence quarters. In date order assign the first, third and fourth of each five quarters to training, the second to a first comparison and the fifth to a final comparison. Publish all predictions for each group of 32 before reading either comparison set. Publish the first comparison results before opening the last set. No re-ranking or adjustment between comparisons. Catalogs may use the whole mission.
2. [Mask the catalog transits and flatten each quarter](sunrise.py) with a robust Gaussian trend. Use both aperture and corrected light. [Search](insidesearch.py) from 0.48 days to the smaller of 16 days or 86% of the catalog period. Estimate a duration of 0.061 days times the cube root of period in days divided by density in solar units. Round to the nearest odd number of samples between 1 and 13. [Accumulate scores](phase109.cpp) for both signs with at least 12 contributing cycles.
3. Keep five dips and five brightenings per star. Avoid duplicates and near-integer ratios through 12 with the known signal or a stronger choice of the same sign. Refine epoch, period and duration on the training data with [exposure-integrated boxes and local reference intervals](suncheck.py). The statistic is the lower of the two standardized channel scores, capped at 1.6 above the weakest score after dropping one quarter.
4. In the out-of-event training measurements, find the strongest harmonic through 23.9 cycles per day by summing standardized powers over quarters. Keep that harmonic number fixed. Also score the signal with a wave at that frequency removed. Fit the constant, sine and cosine in each quarter outside an exclusion around every predicted event. This is a veto motivated by Kepler-136 and Kepler-414.
5. Training requires initial score ≥5.2, refined score ≥4.5, score after wave removal ≥3.5, coverage in at least five quarters and both channels in the predicted direction in at least 65% of covered quarters.
6. [Combine both comparisons](insidejudge.py) with the smaller of the pooled score and the weaker set's score plus two. Require ≥4.4, ≥3.5 after removing the competing harmonic and at least 65% sign agreement. For each of 131,072 draws, shift phase independently in each quarter, sharing that shift across all ten forecasts. Take the maximum combined score across both signs. Multiply the plus-one upper tail by 256 and require ≤0.05. This is conditional on the phase-shift assumption. The test cannot exclude a signal from a contaminating binary or a known planet.

## Rerun

Use a fresh directory with the published scripts and input catalogs available. Use the same working directory for every stage of a group. Substitute the group number, 1 through 8. The forecast cache is local to this search.

    python insideplan.py plan --fetch
    python insidecatalog.py --gather
    c++ -std=c++17 -O3 phase109.cpp -o phase109
    python insideplan.py 1 train
    python insidesearch.py 1
    python insidecatalog.py 1

After recording the training results, run the following.

    python insideplan.py 1 check
    python insidejudge.py 1

After recording those results, run the final comparison.

    python insideplan.py 1 confirm
    python insidejudge.py 1 --final

The [catalog comparison](insidecatalog.py) uses BKJD 125–1600 and flags both close periods and approximate overlaps. Its input snapshots may change. Reuse the published filtered tables to repeat the comparisons offline.

## Can the method recover real inner planets?

Use 45 previously studied [Kepler systems](TURN.md) with at least 13 observed quarters. Require the innermost catalog signal to fall within the search range defined by the next object. These systems are outside the new 256. Mask only the second catalog signal, then run the search and both comparisons using the same three-way split and 256-star penalty as above. This treats the inner planet as unknown and leaves some additional planets visible. A recovery requires a dip with less than one catalog duration of drift in 1,400 days and a center error under 0.55 duration at the forecast epoch.

| Catalog depth | Tested | Recovered in training | Passed both comparisons |
|---|---:|---:|---:|
| Under 150 ppm | 8 | 7 | 6 |
| 150 to under 300 ppm | 7 | 7 | 6 |
| At least 300 ppm | 30 | 30 | 30 |
| All | 45 | 44 | 42 |

Kepler-444 b did not appear in the five dimming forecasts. Kepler-136 b had a combined score of 16.30, yet its adjusted tail of 0.121 missed the threshold in a field with [large periodic fluctuations](TURN.md). KOI 1574.03 reached 3.12. This sample includes catalog candidates. It was selected for having detectable transits in the first place, so these fractions cannot serve as completeness estimates for new planets.

**One strong signal can produce many passing periods.** In addition to the 42 direct recoveries, 109 other dip periods and 51 brightenings passed. I then masked all catalog signals including the inner one, with the measured timing corrections in [turnsearch.py](turnsearch.py), and rescored the exact same predictions. I retained their original initial scores and harmonic numbers. None of the 202 passes still qualified on the recalculated training measurements. The largest remaining combined comparison score was 2.23. The 42 direct recoveries had insufficient measurements at their predicted times, represented by −1000000. These results support checking individual event overlap with known orbits, even when the trial periods are different.

[Recoveries](insidecontrol.csv) · [All control forecasts](insidecontroldetail.csv) · [Results after masking](insideremove.csv)

To rerun [the recovery](insidecontrol.py) and [masking check](insideremove.py), start in the directory containing the complete [TURN data and executable](TURN.md). The old sample has already been inspected in other analyses. Each control uses a fresh split within this test.

    python insidecontrol.py
    python insideremove.py

## First group

31 of 32 stars meet the coverage cut. There are 986,301 samples in 323 training files. Of 310 predictions, 40 dips and 56 brightenings meet the training criteria. None of the forecasts matched a catalog period within 0.17% or overlapped more than half its predicted centers with a single comparison entry by the initial screen. The 117 check files and 88 final comparison files remain unopened for this search.

| Field | Period, days | Training score | Score after wave removal | Depth, ppm |
|---|---:|---:|---:|---:|
| Kepler-1783 | 6.92114 | 6.85 | 6.84 | 65 |
| Kepler-1088 | 7.73384 | 6.49 | 5.97 | 25 |
| Kepler-519 | 14.70087 | 6.28 | 6.21 | 44 |

[Forecasts](inside01_pred.csv) · [Catalog checks](inside01_cross.csv) · [Quarter assignments](inside01_index.csv) · [Source files and checksums](inside01_train.csv)

**First comparison.** I tested the [recorded clocks](https://github.com/Krishiv-Thakuria/wonder/tree/5005b51fe6cdf692c3a9246f931a5f07ccf657a8/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) on 347,311 samples from 117 files. None of the eligible forecasts reached 2.4, the minimum necessary to pass the combined rule. The highest eligible dip score was 2.02 toward Kepler-96. The three training leaders above scored 1.17, 0.02 and −0.36 in that order. The second comparison remains unopened here. Keep every forecast to measure how they behave across the two tests.

[First comparison files](inside01_check.csv) · [Scores](inside01_checkscore.csv) · [By quarter](inside01_checkparts.csv)

**Final comparison.** After [recording the first comparison](https://github.com/Krishiv-Thakuria/wonder/tree/dfb574cad302d919f0284239b7b65a459e020466/discover-a-previously-unknown-exoplanet-by-searching-nasa-s), I tested all 310 predictions on 320,296 more samples in 88 separate files. None of the 40 eligible dimmings reached 2.4 in the second comparison. The strongest combined dip, at 7.44787 days toward Kepler-96, scored 2.62 against a minimum of 4.4. The strongest eligible brightening scored 2.74 combined. No signals pass.

[Final files](inside01_confirm.csv) · [Both comparisons](inside01_confirmscore.csv) · [Quarter contributions](inside01_confirmparts.csv)

## Second group

31 of 32 stars qualify. KIC 9674789 has only five quarters. After retrying interrupted transfers I checked the quarter counts for all 31 stars. The 315 training files provide 1,017,056 measurements and 310 forecasts. Of these, 21 dimmings and 68 brightenings pass the training cuts. Both catalog overlaps are on KIC 2715135 and both fail the training cuts. The 0.96831-day dimming repeats an earlier Kepler trigger. Of the eligible dimmings, these rank highest.

| Field | Period, days | Training score | Score after wave removal | Depth, ppm |
|---|---:|---:|---:|---:|
| KIC 8905246 | 5.09971 | 5.85 | 5.61 | 57 |
| Kepler-1507 | 10.80057 | 5.62 | 5.61 | 44 |
| Kepler-1945 | 3.16388 | 5.59 | 5.30 | 60 |

The first 118 comparison files and final 89 files remain reserved.

[Forecasts](inside02_pred.csv) · [Catalog checks](inside02_cross.csv) · [Quarter assignments](inside02_index.csv) · [Source checksums](inside02_train.csv)

**First comparison.** All three leading [predictions](https://github.com/Krishiv-Thakuria/wonder/tree/9acc294ca3bfe7b2e4b6c6843f1fc989b8b4566a/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) weakened in the 356,835 comparison measurements. In table order they scored −1.07, +0.92 and −0.15. No eligible dip reached the necessary 2.4. Two brightenings did, including a score of 6.07 at 3.44896 days toward KIC 11856178. We will still check every clock on the final files, with no new choices.

[Files](inside02_check.csv) · [Scores](inside02_checkscore.csv) · [By quarter](inside02_checkparts.csv)

**Final comparison.** Following [the first test](https://github.com/Krishiv-Thakuria/wonder/tree/97fd5d0290093ae8a8e819042c98e44874dfb24d/discover-a-previously-unknown-exoplanet-by-searching-nasa-s), I measured 339,846 samples in 89 further files. No signal passed. The prominent 3.44896-day brightening scored only 0.34 in this last test.

The most consistent qualifying dip was the first choice toward Kepler-1848 at 2.47768482 days. Its corrected depths in training, first comparison and final comparison were 36.7, 33.8 and 34.1 ppm. Both reductions showed a loss in 15 of 17 quarters. It still scored only 3.46 in the combined comparison, with an adjusted upper tail of 0.400. It is worth checking for contamination, but it fails the original detection test.

[Files](inside02_confirm.csv) · [Outcomes](inside02_confirmscore.csv) · [Quarter contributions](inside02_confirmparts.csv)

## Third group

31 of 32 stars meet the coverage rule, with 1,015,918 measurements in 312 files. KIC 8361905 has only eight quarters. Of 310 forecasts, 25 dimmings and 59 brightenings meet the training cuts. None met the initial catalog overlap flags. The 118 first comparison files and 88 final files remain reserved.

| Field | Period, days | Training score | Score after wave removal | Depth, ppm |
|---|---:|---:|---:|---:|
| KIC 8546542 | 1.41734 | 6.17 | 6.17 | 48 |
| Kepler-1064 | 5.97504 | 5.76 | 5.52 | 53 |
| KIC 10917433 | 4.69310 | 5.69 | 5.52 | 22 |

[Forecasts](inside03_pred.csv) · [Catalog checks](inside03_cross.csv) · [Quarter assignments](inside03_index.csv) · [Source checksums](inside03_train.csv)

**First comparison.** None of the 25 eligible dips or 59 eligible brightenings reached the necessary 2.4. In 359,043 measurements the best eligible dimming scored 2.06 at 3.95335 days toward Kepler-1465. The 5.97504-day dimming toward Kepler-1064 fell to 1.54. All [recorded predictions](https://github.com/Krishiv-Thakuria/wonder/tree/6cde16d56a82dd93cc7e711de2b832cae896ffb5/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) remain in the final test.

[Files](inside03_check.csv) · [Scores](inside03_checkscore.csv) · [By quarter](inside03_checkparts.csv)

**Final comparison.** After [recording the first comparison](https://github.com/Krishiv-Thakuria/wonder/tree/93df35dd3348988f322cb886ce1805bf6ff1cbdc/discover-a-previously-unknown-exoplanet-by-searching-nasa-s), I measured 339,597 more samples. No eligible signal passed. The leading combined dip was the 5.97504-day forecast toward Kepler-1064. It scored 2.39 in this last set and 2.88 combined. The leading combined brightening scored 1.29.

[Files](inside03_confirm.csv) · [Outcomes](inside03_confirmscore.csv) · [Quarter contributions](inside03_confirmparts.csv)

## Fourth group

The 32 fields have 1,029,139 training measurements in 315 files. There are 320 trials, including 37 dimmings and 58 brightenings that clear the training cuts. Three trials have close periods or substantial overlap with previously recorded events. KIC 11811382 has a prominent variation near 0.53065 days, which matches an existing detection. Its strongest dip fails the isolation test after removing a wave at four times the frequency. Three leading eligible dips are all toward Kepler-1229, with periods 1.17747, 1.76616 and 7.65335 days. Their ratios suggest multiples of the same short oscillation. Look for a common source before interpreting any of these.

[Forecasts](inside04_pred.csv) · [Catalog checks](inside04_cross.csv) · [Quarter assignments](inside04_index.csv) · [Source checksums](inside04_train.csv)


**First comparison.** In 364,600 measurements from 119 files, only three eligible dips and two eligible brightenings reached 2.4. All three dips are at Kepler-1229. The 1.17747-day prediction scored 4.72, the 7.65335-day one 4.58 and the 2.94371-day one 3.35. The brightening at nearly the same period as the first dip scored 4.36. The KIC 11811382 brightening scored 49.12 but shares the previously flagged 0.53065-day period. Keep all the [predictions](https://github.com/Krishiv-Thakuria/wonder/tree/9bf23999783a3b1dbbdf4e17e2178356b1135449/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) for the final comparison.

[Files](inside04_check.csv) · [Scores](inside04_checkscore.csv) · [By quarter](inside04_checkparts.csv)


**Final comparison.** No dip passed in another 334,328 samples [after the first comparison](https://github.com/Krishiv-Thakuria/wonder/tree/1681557b6a6c809aac91ddf690a7012096217d7a/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). The single passing **brightening** is KIC 11811382 at 0.53065 days, already flagged as a catalog match. Its combined score is 49.88, dropping to 4.62 with the strongest wave removed. The three leading dimmings at Kepler-1229 have combined scores from 4.53 to 5.36. All three fall below 3.5 after removing the competing wave. The adjusted tails are all one.

[Files](inside04_confirm.csv) · [Results](inside04_confirmscore.csv) · [Quarter contributions](inside04_confirmparts.csv)


## Fifth group

Twenty-nine fields provided enough visits for a comparison. The 282 training files contain 944,816 measurements. Among 290 trials, 27 dimmings and 72 brightenings meet the training criteria, with no close catalog matches under the original tests. The leading eligible dip and brightening are both at Kepler-1938, with periods of 9.80743 and 7.84902 days. The next two dimmings are at Kepler-513 and Kepler-1965.

[Forecasts](inside05_pred.csv) · [Catalog checks](inside05_cross.csv) · [Quarter assignments](inside05_index.csv) · [Source checksums](inside05_train.csv)


**First comparison.** None of the 27 eligible dimmings reached 2.4 in the first 330,059 comparison measurements. The leader was Kepler-1789 at 12.49661 days with 2.09. Only one brightening exceeded 2.4. It scored 2.81 at 3.56807 days toward Kepler-1966. The full [prediction list](https://github.com/Krishiv-Thakuria/wonder/tree/d44237090631a3ebeed897066d5da4128c8ef3a1/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) remains in the second comparison.

[Files](inside05_check.csv) · [Scores](inside05_checkscore.csv) · [By quarter](inside05_checkparts.csv)


**Final comparison.** No signals passed in 300,655 further measurements [following the first comparison](https://github.com/Krishiv-Thakuria/wonder/tree/e4be214c667d8b29ec5fc15c7da57762080c4d21/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). The highest combined score among the 27 eligible dimmings was 2.01 toward Kepler-1965 at 15.5177 days. The best brightening was at Kepler-1938 with 3.64.

[Files](inside05_confirm.csv) · [Results](inside05_confirmscore.csv) · [Quarter contributions](inside05_confirmparts.csv)


## Sixth group

The first 1,049,185 measurements across 32 targets produced 31 eligible dimmings and 62 eligible brightenings. The strongest dip is at 2.43151 days toward Kepler-801 with score 6.27. The strongest brightening is at 2.77528 days toward KIC 5087223 with score 6.09. The catalog screen flagged none of the 320 periods. Compare all of them first on the 121 files tagged check and then on the 90 tagged confirm.

[Predictions](inside06_pred.csv) · [Training files](inside06_train.csv) · [Catalog screen](inside06_cross.csv) · [Split](inside06_index.csv)

**First comparison.** The strongest eligible dimming and brightening among [the saved periods](https://github.com/Krishiv-Thakuria/wonder/tree/b0359369045085b635e209fb2b6b92fe3fbd86df/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) fall on nearly the same 0.48472-day period at KIC 7204233, with scores 3.15 and 3.41. Another signal there at 0.50018 days scores 7.22 but was ineligible and falls to 0.26 after removing a wave. The 2.43151-day trial at Kepler-801 fell to 1.12. The first comparison used 367,907 measurements.

[Files](inside06_check.csv) · [Scores](inside06_checkscore.csv) · [By quarter](inside06_checkparts.csv)

**Final comparison.** No signal passed the [two reserved sets](https://github.com/Krishiv-Thakuria/wonder/tree/12a49b3556ec438abb17cd97182f32209ac4f589/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). The last 352,166 measurements give scores 1.75 and 1.71 for the dip and brightening near 0.48472 days at KIC 7204233. Combined scores were 3.60 and 3.71. No other eligible dimming exceeded 1.82 in the combined comparisons.

[Files](inside06_confirm.csv) · [Results](inside06_confirmscore.csv) · [Quarter contributions](inside06_confirmparts.csv)

## Seventh group

I selected 35 dimmings and 73 brightenings from 320 hypotheses in 1,074,211 training samples. The leading eligible dip is in the Kepler-582 field at 12.32039 days with score 6.21. The strongest brightening is in the KIC 9019191 field at 0.76623 days with score 9.78. Another brightening there repeats about 15 times more slowly. The catalog test flagged none. Compare all predictions against the 122 and 91 additional files in turn.

[Predictions](inside07_pred.csv) · [Training files](inside07_train.csv) · [Catalog screen](inside07_cross.csv) · [Split](inside07_index.csv)

**First comparison.** Of the 35 eligible dimmings in the [forecasts](https://github.com/Krishiv-Thakuria/wonder/tree/d5d90863bc80a629b3528d63c8290f629429616b/discover-a-previously-unknown-exoplanet-by-searching-nasa-s), only the 13.71747-day prediction for KIC 8364232 reaches 2.4 in the first 372,284 comparison samples. It scores 2.82. Both brightening predictions at KIC 9019191 recur with scores 5.27 and 4.28. Keep all periods and signs unchanged for the second test.

[Files](inside07_check.csv) · [Scores](inside07_checkscore.csv) · [Quarter contributions](inside07_checkparts.csv)

**Final comparison.** No passes after another 353,581 measurements. The [strongest dip in the first test](https://github.com/Krishiv-Thakuria/wonder/tree/141513142829cddbc983349ba3484a6f9f595784/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) scored only 0.89 in the second. Its combined score of 2.52 still led the eligible dimmings. The strongest brightening at 0.76623 days toward KIC 9019191 reached a combined 4.44 before wave removal, 3.21 after, and failed the phase comparison.

[Files](inside07_confirm.csv) · [Results](inside07_confirmscore.csv) · [Quarter contributions](inside07_confirmparts.csv)

## Eighth group

I retained 31 fields with 1,004,155 measurements. KIC 9047416 has just one quarter. The strongest of 31 eligible dimmings is at 2.73158 days near KIC 6859546, with score 6.23. The strongest of 84 eligible brightenings is at 2.76598 days near KIC 11350118 with 5.85. The catalog check identified a different dip near KIC 9881660 at 3.25411 days matching the nearby Kepler-140 b both in time and period. Count it as known. Retain all 310 hypotheses for the comparisons in 112 and 83 files.

[Predictions](inside08_pred.csv) · [Training files](inside08_train.csv) · [Catalog screen](inside08_cross.csv) · [Split](inside08_index.csv)

**First comparison.** The [forecast list](https://github.com/Krishiv-Thakuria/wonder/tree/40b6186b7d05ba7e0b4cf00f8c883b7ef9f6d689/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) contained 115 eligible hypotheses. None reached 2.4 in the next 351,576 measurements. The leading eligible dip was 1.00 at 10.56076 days in the Kepler-600 field. The leading eligible brightening scored 2.34 at 14.12973 days at Kepler-1466.

[Files](inside08_check.csv) · [Scores](inside08_checkscore.csv) · [Contributions](inside08_checkparts.csv)

**Final comparison.** No signal passed in the 311,572 further measurements [after the first 112 files](https://github.com/Krishiv-Thakuria/wonder/tree/784ccca377b803b921db4eb004b70630c2a67b51/discover-a-previously-unknown-exoplanet-by-searching-nasa-s). The leading eligible dip was at 12.73337 days near Kepler-1874 with combined score 1.35. The leading eligible brightening at 14.12973 days near Kepler-1466 scored 2.42.

[Files](inside08_confirm.csv) · [Results](inside08_confirmscore.csv) · [Contributions](inside08_confirmparts.csv)

## All eight groups

Of 256 planned fields, 249 met the coverage criteria. The file counts sum to 8,120,781 training samples and 2,849,615 plus 2,652,041 comparison samples. There were 2,490 predictions, evenly split between dimmings and brightenings. Training admitted 247 dimmings and 532 brightenings. **Zero dimmings passed.** The lone passing brightening at KIC 11811382 was already flagged. The [Kepler-1848 follow-up](K1848.md) is an interesting weak signal below threshold. A separate [exterior search](RIM.md) starts with other fields and reverses the geometry.
