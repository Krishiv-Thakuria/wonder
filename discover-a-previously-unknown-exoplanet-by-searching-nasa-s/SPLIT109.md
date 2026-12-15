# Search for additional planets on separate dates

The aim is to predict a signal on dates excluded from the search. Three well-studied fields serve as development checks. Their light curves have already been analyzed here. They cannot provide fresh confirmation of a discovery.

## Development checks

Split each field's two-minute sectors chronologically, withholding the second, fifth, eighth and so on. In each case the top [training dip](training_control109.csv) lands near the expected period. In TOI-6257 a brightening outranks it. Keep the new training period, width and epoch exactly as found. No use of improved times from older analyses in the tests below.

| Host | Predicted days | Training score | Held windows | Held corrected | Held raw | Worst after leaving out one sector | Pass |
|---|---:|---:|---:|---:|---:|---:|---|
| TOI-1630 | 4.573793 | 7.66 | 14 | 4.76 | 4.40 | 3.20 | Yes |
| TOI-1438 | 2.461797 | 7.00 | 110 | 2.91 | 2.93 | 2.24 | No |
| TOI-6257 | 11.666780 | 6.22 | 7 | 2.09 | 1.89 | 1.16 | No |

The only signal to pass was [already flagged by a telescope pipeline](EXTRA54.md). TOI-1438 falls below the fixed minimum score even though just 82 of 8,192 shifts of the six top predictions of either sign scored as high. The corresponding count for TOI-6257 was 886. The results make the two leads less persuasive under this split. One cannot combine these trial fractions with earlier ones as independent evidence. See the [table of all predictions](held_control109.csv), [event measurements](events_control109.csv) and [trial maxima](shifts_control109.csv).

Run from this folder after installing the README dependencies. The control script downloads the public TESS files and saves only time, raw flux and corrected flux for good cadences. A C++17 compiler is required. The small synthetic check compares the C++ scores with an independent NumPy fold and checks local depths on sloping baselines.

    c++ -std=c++17 -O3 phase109.cpp -o phase109
    python test109.py
    python controls109.py

## Plan for different stars, before opening their light curves

1. Read the public light curve manifests for sectors 1 through 109 as text. Use the ExoFOP TOI and community catalogs and the NASA Exoplanet Archive planet table. Skip the earlier host lists and quiet-star sample. Select systems with a reported small planet or candidate, at least ten two-minute files and at least 24 sectors between the first and last sector numbers. The first 60 eligible systems ordered by stellar radius squared times a brightness penalty divided by the square root of sector count enter this test. Exact cuts and the sensitivity proxy are in [choose109.py](choose109.py).
2. Withhold every third sector beginning with the second. Search only the other dates. Mask catalog transit windows, excluding known periods and selected harmonics. Use the same time and quality cuts for corrected and raw photometry. The search itself uses corrected data. Measure the contrast between a central window and the line joining sideband means. Standardize by the median and robust scatter for each sector and duration, then clip symmetrically at 4.5.
3. Search from 0.72 to 25 days on a logarithmic grid with 20-minute phase spacing. Test two fractions of a central circular transit duration, rounded to a bank of widths from 0.04 to 0.30 days. Use at least eight windows. The score is the signed sum of local standardized depths divided by the square root of event count. Retain six peaks per sign per host with relative period separation of at least 0.001. Publish predictions before fetching the reserved data.
4. On reserved sectors, use each fixed prediction on both raw and corrected flux. Keep the lower score and recompute after excluding each sector. Use 8,192 trials with independent time offsets per sector, uniform over 0 to 27 days, shared between simultaneous stars, signs, products and periods. For each trial take the largest weaker score over the survey. Use both signs. The primary comparison includes the top prediction per sign per field. A separate broader comparison covers all six per sign. Include all predictions in the simulated maxima regardless of coverage.
5. Flag only if at least six windows occur across at least three sectors, the weaker held score is at least three, any single sector can be removed while retaining at least two, and the fraction of simulated maxima reaching the observed score is at most 0.05 with a plus-one correction. The primary rule applies only to the top prediction of each sign per field. Additional peaks can qualify only against the broader comparison. Report both comparisons, including failures.

These are screening diagnostics. They assume that shifting time preserves a useful comparison to nuisance signals. They do not account for every form of coherent astrophysical variability, undetected blends or repeated choices among earlier searches. Every survivor still needs independent follow-up.

## Fixed sample for the new search

The catalog and manifests yielded 218 eligible fields comprising 5,805 two-minute files. We selected the first 60 according to the rule above. The [frozen sample](sample109.csv) contains 1,228 training and 612 test files. All 1,840 names are distinct, with no files in the preceding light curve downloads. Each system has 10 to 44 files. Fourteen have more than one reported small planet or candidate. The observations span sectors 1 to 102, with different coverage by target. An absence from the preceding downloads does not imply that other researchers have never studied those sectors.

Rebuild the sample with live catalogs using the commands below in a separate checkout. A manifest request can time out. Run files109.py again to retry missing sectors. The two-minute names are parsed as text. No downloaded command is run.

    python catalogs.py
    python files109.py
    python choose109.py

To run the locked search, use the committed sample. Repeat the training fetch if any files are missing. The compact extraction retains only valid times, corrected and raw measurements and hashes. The scan runs on any complete fields and resumes as more become available. Real test data are reserved until training predictions are published.

    c++ -std=c++17 -O3 phase109.cpp -o phase109
    python test109.py
    python compact109.py train
    python scan109.py

A [training-only investigation of L 98-59](L98.md) identifies a nearby eclipsing star under all six dip predictions. The locked test still includes the original six.

A separate [TOI-1860 training check](STAR1860.md) finds that the reduction and choice of local baseline matter greatly near a known stellar rotation period.

## Fixed training results before retrieval of the reserved files

All 1,228 training products yielded measurements, totaling 19,318,728 valid two-minute samples. The search generated 720 fixed predictions with 41,314 event measurements. The [prediction list](predictions109.csv) has SHA-256 `d41a7da4a4324675ce38d236b23473acf7b427eb24f2ba726ce0523b497b9897`. The 612 test products were absent from the extraction directory at the time of the check.

[Training file identities and hashes](trainfiles109.csv) · [Raw and corrected scores](paired109.csv) · [Individual events, gzip CSV](training_events109.csv.gz) · [Matches to previous pipeline detections](aliases109.csv)

Twelve of the 60 leading dimmings and nine of the 60 leading brightenings score at least six in both reductions of the same data. Neither the raw score nor a match to a past detection changes the ranking. The three highest corrected dip scores belong to TOI-175, TOI-1224 and TOI-218. The latter two have even higher scores for brightenings.

* All six dip periods on TOI-175 match multiples of an earlier threshold crossing. The [eclipsing neighbor](L98.md) explains them. Two other predictions allow only partial matches to long-duration pipeline triggers on TIC 420112589 and TIC 377293776. The [pipeline search](TRIGGERS.md) checks a finite set of reports. Absence of a match cannot certify novelty.
* On TOI-186, the leading 19.60348-day trial scores 7.52 in corrected and 2.77 in raw flux. One event at BTJD 1413.347 shows a 1,935 ppm dip in corrected flux and an 11,828 ppm brightening in raw flux. The weaker score after omitting one sector can fall to 1.42.
* On TOI-1154 the two strongest 9.76969 and 17.09703-day trials score 7.30 and 7.11 in corrected flux but only 3.59 and 2.47 in raw flux. Ten training windows agree within their 0.135-day duration. They cannot serve as independent corroboration.

The first three commands check the saved results without downloading telescope data. The remaining commands rebuild the training predictions before test data are present. In an existing training run the scan can resume from the previous field boundary.

    python audit_sample109.py
    python lock109.py
    python identify109.py 109
    c++ -std=c++17 -O3 phase109.cpp -o phase109
    python test109.py
    python compact109.py train
    python scan109.py
    python repeat109.py
    python lock109.py --before-test

[Training comparison of two almost equal periods](PAIR109.md) checks how the baseline and measurements half an orbit away affect TOI-1224 and TOI-1438.

[Results on the reserved sectors](HELDTESS.md) include the decision for every prediction.
