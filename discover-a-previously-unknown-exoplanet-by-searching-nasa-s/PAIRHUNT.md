# Search for planets passing across both stars of detached TESS binaries

I selected 150 additional binaries from the [Prša et al. TESS-EBs release](https://doi.org/10.17909/t9-9gm4-fx30). The [selection script](pairlist.py) uses positions in the binary orbit and eclipse measurements already estimated from TESS. It reads no light curves. It excludes the earlier [M-dwarf sample](TWINS.md), CM Dra and the white dwarf list. These 150 new systems have 1,894 two-minute visits across the first 109 sectors. Each has at least five visits, two stellar eclipses with similar depths and an orbital period between 0.8 and 6 days. The stars disappear behind each other roughly half an orbit apart. We use this to approximate circular motion.

The [input list](pairlist.csv) reserves every third visit starting with the second. The split applies to the new planetary search. The stellar catalog already drew on the first 26 sectors. Groups interleave targets by a brightness and size estimate at fixed total mass. The public list defines group membership.

## Search

Fit the two stellar eclipse clocks on training visits and mask their neighborhood. Reject inadequate eclipse clocks and very noisy or sparse data using [the scanner](pairscan.py). Use the [earlier algorithm](TWINS.md) to remove slowly changing light and the recurrent binary waveform. The scale of the binary separation cancels out of predicted crossing times. Approximate the half-chord in separation units as 0.4 times the sine of π times the catalog eclipse width in phase.

Try two approximations for the motion of the stars. The first assumes equal masses. The second uses the fourth root of the eclipse depth ratio as a proxy for the mass ratio. The latter is a search template only. Brightness, grazing geometry and stellar evolution can all break that relationship. Each approximation has both forward and reverse planet motion. Also search a stationary source. Test both dips and brightenings. Search periods from the greater of five days and 4.08 stellar periods out to 96 days or the phase resolution limit. Take eight leading separated periods per sign and path, then rescore those 80 predictions per star at native cadence.

## Reproduce from this folder

    python files109.py
    python pairlist.py select
    c++ -O3 -std=c++17 cmfold.cpp -o cmfold
    python pairlist.py train 1
    python pairscan.py 1

The first two commands reconstruct the selection and may be skipped when using the committed list. Replace 1 with another group number from 1 through 8 to run a different group. Observations come from [MAST](https://archive.stsci.edu/tess/).

## Decision fixed before opening reserved visits

We use the [same comparison statistic as in the initial binary survey](TWINS.md). The weaker of the two standardized brightness scores is capped at 1.8 above the weakest leave-one-visit-out score and, on moving tracks, at 1.8 above the weaker projected star's score. Require at least 32 samples, eight samples in each of two or more visits and ten samples on each star for moving tracks. Equal masses and equal projected chords mean the two directions exchange the labels of the stars. Their duplicate sums are intentional controls.

For each binary make 32,768 sets of random phase shifts, independent by visit but shared across all 80 predictions within the visit. Compare each actual score against the maximum of all 80 in each set, including the fixed paths and brightenings. This uses the noise of that particular system. Correct the resulting plus-one tail for all 150 systems, including any excluded for quality. At most nine maxima may meet or exceed the score for the adjusted tail to stay below 0.05. Save the 64 largest maxima per star to permit checking the threshold.

Flag a lead only with that tail, a training score of at least 3, a comparison score of at least 4.5, two distinct covered planetary cycles in both sets, and a positive contribution in both fluxes in at least 65% of comparison visits with eight samples. A brightening that passes is an adverse control. Persistent stellar rhythms, aliases and correlated systematics can fool this test. A pass would need independent astrophysical scrutiny.

After the forecast is published, use the following to download and test a comparison group.

    python pairlist.py test 1
    python paircheck.py 1 --measure

Use `python paircheck.py 1` to review training tables alone. Add `--held` to check the published comparison tables.

## First group

All 19 systems met the training requirements. The 162 training light curves provide 2,550,881 two-minute measurements before additional masks. The [1,520 forecasts](pairpred1.csv) include both directions of the symmetric case, both directions of the depth-based proxy and the fixed control. Of those, 389 dimmings and 361 brightenings clear the minimum score and cycle cuts in training. The 81 reserved visits have yet to be retrieved for this test.

[Source checksums](pairtrain1.csv) · [Eligibility](pairflag1.csv) · [Binary models](pairstar1.csv) · [Eclipse centers](pairtime1.csv) · [Usable samples](pairclean1.csv) · [Training scores](pairscore1.csv)

### Group 1 comparison

No passes. After [freezing predictions](https://github.com/Krishiv-Thakuria/wonder/tree/875850bf378acd274e8de39fb5174edd07518dde/discover-a-previously-unknown-exoplanet-by-searching-nasa-s), the 81 comparison visits supplied 1,298,627 measurements before additional masks. A fixed-source trial on TIC 377190161 gave a striking score of 16.64, with a dip in all eight covered visits. The survey-adjusted tail was 0.174. The strongest brightening was on that same binary, with adjusted tail 0.682.

[Files](pairtest1.csv) · [Coverage](paircheck1.csv) · [Outcomes](pairheld1.csv) · [Leading shifted scores](pairmax1.csv) · [Individual events for stronger scores](pairevents1.csv)

### Why 8 of 8 can still be a false alarm

TIC 377190161 is [RX Draconis](https://simbad.idia.ac.za/simbad/sim-id?Ident=V%2A+RX+Dra), an [eclipsing binary with pulsations](https://www.sciencedirect.com/science/article/abs/pii/S1384107624000484). The fixed-source trial at 41.64370 days is 10.9982 binary periods. I compared its 6.4-hour windows to others exactly one or more stellar periods away, within half the trial period, with at least 70% coverage and two other windows available. The trial is fainter than the comparison median in both reductions in all 17 qualifying training and all seven qualifying comparison visits. This check alone would have been misleading.

I fitted sinusoids using only the training visits and excluded 0.4 days either side of every predicted event. In ten-minute bins outside stellar eclipses I removed a piecewise linear trend with two-day knots and five binary harmonics separately in each sector. I projected each sinusoid through the same nuisance fit. The dominant frequency, **1.176686 cycles per day**, completes **49.00157 cycles** between successive predictions. A 41.64-day search can repeatedly sample the same pulsation minimum.

I subtracted the estimated waves from the original two-minute comparison light curves before the same binary cleaning and scoring. This is a diagnosis prompted by seeing the test outcome.

| Waves estimated on training visits | Comparison score | Visits showing a loss in both reductions | Median raw-aperture loss in ppm |
|---:|---:|---:|---:|
| 0 | 16.64 | 8 | 643 |
| 1 | 1.88 | 5 | 110 |
| 4 | 1.12 | 5 | 139 |
| 16 | 1.36 | 5 | 37 |
| 32 | 2.48 | 6 | 93 |

The strongest oscillation alone accounts for most of this result. I would drop this clock. The initial exploratory fit using all visits and two exclusion widths also found this frequency. Its extrapolation over gaps is unreliable, especially for corrected brightness in sector 57.

[Matched phases](phase377190161_1_7.csv) · [Exploratory frequencies](rxfreq.csv) · [Residuals](rxwave.csv) · [Shape](rxshape.csv) · [Training waves](rxtrained.csv) · [Original scoring after subtraction](rxresidual.csv)

    python pairphase.py 1 377190161 1 7
    python pairwaves.py
    python pairsubtract.py

## Second group

Eighteen of 19 systems qualified. TIC 323968843 failed the cleaning requirements. There are 2,551,152 samples in 160 training files before further masks. The 1,440 forecasts include 440 dimmings and 439 brightenings that meet the training score and cycle cuts. The 78 assigned comparison visits remain unopened for this experiment.

[Forecasts](pairpred2.csv) · [Source checksums](pairtrain2.csv) · [Eligibility](pairflag2.csv) · [Binary models](pairstar2.csv) · [Eclipse centers](pairtime2.csv) · [Usable samples](pairclean2.csv) · [Training scores](pairscore2.csv)

    python paircheck.py 2

**Second group result.** The [published predictions](https://github.com/Krishiv-Thakuria/wonder/tree/ef00fed6ee7fd80f90b2632372ec6e9da78e6ab4/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) gave **no passing dimming** on 1,221,539 measurements in the 78 comparison files. Two brightening controls on TIC 387544749 passed with adjusted tails of 0.0137 and 0.0275. Their periods, 14.09352 and 12.68406 days, are close to five and four and a half binary cycles. The strongest two dimming scores also occur there, at nearly the same periods. [Earlier TESS work](https://academic.oup.com/mnras/article/499/3/4011/5911118) identifies the underlying 2.82-day binary. These are strong warnings about activity or unmodeled eclipses surviving a random phase test.

[Files](pairtest2.csv) · [Coverage](paircheck2.csv) · [Outcomes](pairheld2.csv) · [Leading shifted scores](pairmax2.csv) · [Events](pairevents2.csv)

### What caused the two passes on TIC 387544749?

**A wrong eclipse clock left the stellar eclipses in the data.** The original fit measured just three minima for three unknowns, giving deceptively tiny residuals. The period of 2.81985950 days misplaced the main folded minimum by about 618 minutes in sector 42 and 960 minutes in sector 70. The original masking then left strong recurring features in both directions.

I [searched all stellar phases](pairclock.py) on each training visit, allowing either minimum to be deeper. I scanned an accumulated drift of up to 1.25 binary cycles in either direction, with a penalty favoring small drifts, then repeated the original local fit. Only this system among the first 37 qualified binaries had its deepest measured training minimum outside the old mask on any visit. The revised clock uses [eight training minima](pair387clock.csv). Its period is 2.81869208 days. The once-reserved minima are within 0.35 and 0.81 minutes of the nearest predicted eclipse center.

| Kind | Trial period in stellar cycles | Comparison score | Measurements inside corrected mask |
|---|---:|---:|---:|
| Dimming | 4.999936 | 19.58 | 188 / 188 |
| Dimming | 4.499982 | 16.27 | 135 / 135 |
| Brightening | 5.000020 | 23.29 | 172 / 172 |
| Brightening | 4.499982 | 22.59 | 137 / 137 |

[Recalculation](pair387.py) · [Scores](pair387.csv) · [Events](pair387parts.csv) · [Six visits](pair387visits.csv) · [Clock audit for group 1](pairclock1.csv) and [group 2](pairclock2.csv) · [Training centers for group 1](paircenters1.csv) and [group 2](paircenters2.csv)

No usable data remain at those predictions. The stored −1000 means insufficient coverage. I designed this check after seeing the passes. For subsequent groups I will retain the original search, report the phase audit before the comparison and treat a match to a missed eclipse as a veto on interpretation. A clean audit of the deepest minimum does not guarantee that both eclipses are fully excluded.

    python pairclock.py 1
    python pairclock.py 2
    python pair387.py

## Third group

Eighteen systems qualified. TIC 278861826 did not meet the original stellar eclipse criteria. The training set has 2,522,677 samples from 161 files. The 1,440 forecasts include 427 dimmings and 455 brightening controls that meet the training cuts. All 145 folded training minima examined by the new check fall within the original masks. Keep the forecasts and compare all 85 assigned visits after publishing these files.

[Forecasts](pairpred3.csv) · [Training scores](pairscore3.csv) · [File checksums](pairtrain3.csv) · [Eligibility](pairflag3.csv) · [Binary models](pairstar3.csv) · [Eclipse centers](pairtime3.csv) · [Usable samples](pairclean3.csv) · [Audit](pairclock3.csv) · [Minima](paircenters3.csv)

    python paircheck.py 3
    python pairclock.py 3

**Third group result.** None of the eligible [periods](https://github.com/Krishiv-Thakuria/wonder/tree/3783e8594ed8eba103e6f68b92f5852ef0a1b59d/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) passed in the 1,333,048 measurements from 85 comparison files. The highest comparison scores of either sign came from TIC 329248002, a dimming at 13.80198 days scoring 6.18 and a brightening at 30.56976 days scoring 9.69. Every adjusted tail reached the cap of one among the forecasts that met the training cuts.

[Files](pairtest3.csv) · [Coverage](paircheck3.csv) · [Outcomes](pairheld3.csv) · [Leading shifted scores](pairmax3.csv) · [Events](pairevents3.csv)

## Fourth group

The 144 training files provide 2,296,390 measurements. TIC 172171873 lacked sufficient clean coverage. The other 18 systems give 1,440 forecasts. Of these, 483 dimmings and 445 brightenings qualify for comparison. The separate audit found all 139 folded minima inside the original eclipse masks. Keep all forecasts fixed for the 74 assigned comparison visits.

[Forecasts](pairpred4.csv) · [Training scores](pairscore4.csv) · [File checksums](pairtrain4.csv) · [Eligibility](pairflag4.csv) · [Binary models](pairstar4.csv) · [Eclipse centers](pairtime4.csv) · [Usable samples](pairclean4.csv) · [Audit](pairclock4.csv) · [Minima](paircenters4.csv)

    python paircheck.py 4
    python pairclock.py 4

**Group four processing note.** The first comparison run stopped after six systems. In sector 77 of TIC 405504882 two consecutive samples separated by about 120 seconds rounded to the same two-minute grid position. Only this one of the group's usable comparison light curves failed the spacing check. For this case [the smoothing code](twinclean.py) reconstructs the grid by rounding successive time differences and accumulating the integer spacings. Actual timestamps still set the masks and transit predictions. No prediction, selection rule or score threshold changed. Rerun the full comparison with this correction.

**Fourth group result.** The [unchanged forecasts](https://github.com/Krishiv-Thakuria/wonder/tree/400da5f47d439228d087b26f6dcb4e9e34c2dd43/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) produced no passes on 1,171,157 measurements from 74 files. The strongest qualifying dip was toward TIC 420757505 at 26.12254 days. Its score was 5.96. Three visits showed net dimming and four cycles were sampled. In 39 of 32,768 shifts the strongest comparison score for this binary reached at least that value. The resulting adjusted tail of 0.183 exceeds the 0.05 threshold. The sector 25 first-star window has opposite signs in the two reductions. The sector 73 signal drops from 659 ppm in corrected light to 90 ppm in aperture light. The strongest eligible brightening scored 2.62.

[Files](pairtest4.csv) · [Coverage](paircheck4.csv) · [Outcomes](pairheld4.csv) · [Leading shifted scores](pairmax4.csv) · [Events](pairevents4.csv)

## Fifth group

All 19 systems qualify for comparison. There are 2,010,394 measurements across 125 training visits. Of the 1,520 fixed forecasts, 335 dimmings and 343 brightenings meet the training criteria. All 125 folded stellar minima in the audit fall inside the eclipse masks. The remaining 62 visits will be used for comparison after these files are published.

[Forecasts](pairpred5.csv) · [Training scores](pairscore5.csv) · [File checksums](pairtrain5.csv) · [Eligibility](pairflag5.csv) · [Binary models](pairstar5.csv) · [Eclipse centers](pairtime5.csv) · [Usable samples](pairclean5.csv) · [Audit](pairclock5.csv) · [Minima](paircenters5.csv)

    python paircheck.py 5
    python pairclock.py 5

**Fifth group result.** No eligible [forecast](https://github.com/Krishiv-Thakuria/wonder/tree/1d9e83ec572f8eae78267a16ed3bf4d6b5219c37/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) passed in 994,327 measurements from 62 files. The best qualifying dimming was at 33.09213 days toward TIC 263635510, scoring 2.58. The best brightening scored 3.14. Both adjusted tails reached the cap of one.

[Files](pairtest5.csv) · [Coverage](paircheck5.csv) · [Outcomes](pairheld5.csv) · [Leading shifted scores](pairmax5.csv) · [Events](pairevents5.csv)

## Sixth group

All 19 systems qualify. The training data contain 2,885,505 measurements from 182 visits. There are 1,520 predictions, including 500 dimmings and 464 brightenings that passed the training cuts. All 182 minima fall inside the stellar eclipse masks before and after refining the clock. There are 91 remaining visits to compare once these forecasts are public.

[Forecasts](pairpred6.csv) · [Training scores](pairscore6.csv) · [File checksums](pairtrain6.csv) · [Eligibility](pairflag6.csv) · [Binary models](pairstar6.csv) · [Eclipse centers](pairtime6.csv) · [Usable samples](pairclean6.csv) · [Audit](pairclock6.csv) · [Minima](paircenters6.csv)

    python paircheck.py 6
    python pairclock.py 6

**Sixth group result.** None of 500 eligible [dimming predictions](https://github.com/Krishiv-Thakuria/wonder/tree/4d1089c7045abb1836951530f4c25b74443eb13c/discover-a-previously-unknown-exoplanet-by-searching-nasa-s) passed in 1,456,388 measurements from 91 visits. Four of the brightening controls passed. All four are fixed-period signals at TIC 30313682 near 11, 12, 17 and 15 times the same period of 2.3645 days. The two strongest qualifying dimmings are also near multiples of this period, with adjusted upper tails of 0.691 and 1. This is a reason to investigate shorter variations in the same light curve.

[Files](pairtest6.csv) · [Coverage](paircheck6.csv) · [Outcomes](pairheld6.csv) · [Leading shifted scores](pairmax6.csv) · [Events](pairevents6.csv)

## A Cepheid explains all four brightening controls at TIC 30313682

![OGLE measurements compared with the pulse in TESS](paircep.png)

The [OGLE catalog of classical Cepheids in the Large Magellanic Cloud](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/cep/) lists OGLE-LMC-CEP-0451 only **31.7 arcseconds** from [TIC 30313682](https://simbad.idia.ac.za/simbad/sim-id?Ident=HD+268734). Its period of 2.3645000 days fits every passing brightening to within 0.0002 cycles of a whole multiple. It also fits the two prominent dimming controls in this field.

The first clue came from fitting [oscillations in the original visits](pair303.py). I masked binary eclipses and intervals of 0.4 days on either side of the most relevant forecasts. The first four peaks formed a near-exact harmonic sequence of a 2.36-day wave. The pulse shape showed a rapid rise followed by a gradual decline. [Frequencies](pair303modes.csv) · [Result after subtraction](pair303.csv)

I used all 438 [OGLE I-band measurements of the neighboring star](https://ogle.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/cep/phot/I/OGLE-LMC-CEP-0451.dat) to fit six harmonics at the catalog period. After converting magnitudes to relative flux, I transferred the template directly to TESS dates, leaving its phase fixed. The calculation subtracts 7,000 days from OGLE's HJD minus 2,450,000 and neglects small differences of time standard and light arrival convention compared with a 2.36-day cycle.

For each channel, I estimated a single scale factor using only the discovery visits. I took the median across those visits after removing slow trends and harmonics of the known binary. I subtracted the scaled OGLE wave from all nine comparison visits **without refitting its phase or strength**, then repeated the original cleaning and scoring.

| Forecast | Period in days | Before | With OGLE pulse removed |
|---|---:|---:|---:|
| Brightening | 26.00933 | 12.16 | 2.87 |
| Brightening | 28.37372 | 11.81 | 0.65 |
| Brightening | 40.19687 | 10.57 | 1.74 |
| Brightening | 35.46724 | 9.00 | 2.41 |
| Dimming | 26.00933 | 6.96 | 2.06 |
| Dimming | 28.37372 | 6.44 | 1.58 |

The [independent ground pulse](paircepsources.csv) correlates at 0.996 with the raw TESS aperture profile on the nine comparison visits, using medians in 50 phase bins outside the masked windows after fitting nuisance trends per visit. A second version refits the pulse strength on each comparison visit outside the windows. The checks were motivated by the outcomes. The source identification rests on the position, period, shape and phase all matching.

[Subtraction test](paircep.csv) · [Pulse scale](paircepscale.csv) · [Phase profiles](paircepphase.csv) · [Code](paircep.py) · [Plot](paircepplot.py)

    python pair303.py
    python paircep.py
    python paircepplot.py

## Seventh group

I trained on 3,300,754 samples in 210 visits. Sixteen of 18 fields qualify. TIC 456905229 and TIC 229975095 fail the stellar eclipse checks. There are 1,280 forecasts with 362 eligible dimmings and 355 eligible brightenings. All 178 measured stellar minima fall inside the masks before and after the clock audit. Compare the forecasts in the 105 reserved visits.

A strong fixed-position series in TIC 293954660 has periods near 14.715, 19.619 and 29.431 days. These are close to multiples of 4.905 days, distinct from the 2.814-day eclipses. Look for contamination or another stellar clock even if they repeat.

[Forecasts](pairpred7.csv) · [Training scores](pairscore7.csv) · [File checksums](pairtrain7.csv) · [Eligibility](pairflag7.csv) · [Binary models](pairstar7.csv) · [Eclipse centers](pairtime7.csv) · [Usable samples](pairclean7.csv) · [Audit](pairclock7.csv) · [Minima](paircenters7.csv)

    python paircheck.py 7
    python pairclock.py 7

**Seventh group result.** I measured 362 eligible dip and 355 eligible brightening predictions across 105 reserved visits. Eight dip predictions passed in the same field and zero brightenings passed. [Removing the second eclipse sequence](PAIR293.md) in TIC 293954660 eliminates support for all eight, including the score of 37.34 at 14.71478 days.

[Files](pairtest7.csv) · [Coverage](paircheck7.csv) · [Outcomes](pairheld7.csv) · [Leading shifted scores](pairmax7.csv) · [Events](pairevents7.csv)

## Eighth group

I measured 1,820,794 samples across 114 files. TIC 88479623 failed cleaning. The 17 remaining binaries give 1,360 predictions with 365 dip and 316 brightening hypotheses meeting training cuts. The independent eclipse audit found no missed centers in their 110 visits. TIC 43273020 supplies the strongest fixed-position dimmings, including 86.2025, 77.5791 and 70.5275 days. Nine, ten and eleven cycles of these periods all span roughly 776 days, a warning that the same few events can generate many aliases. I reserved 60 files before comparing the predictions.

[Forecasts](pairpred8.csv) · [Training scores](pairscore8.csv) · [File checksums](pairtrain8.csv) · [Eligibility](pairflag8.csv) · [Binary models](pairstar8.csv) · [Eclipse centers](pairtime8.csv) · [Usable samples](pairclean8.csv) · [Audit](pairclock8.csv) · [Minima](paircenters8.csv)

    python paircheck.py 8
    python pairclock.py 8

**Eighth group result.** No dip or brightening prediction passed on the 60 reserved files. The largest eligible dimming score was 4.16 for TIC 266920154 at 21.27472 days. The predictions sharing a roughly 776-day baseline in TIC 43273020 gave no pass.

[Files](pairtest8.csv) · [Coverage](paircheck8.csv) · [Outcomes](pairheld8.csv) · [Leading shifted scores](pairmax8.csv) · [Events](pairevents8.csv)
