# Using TESS to forecast transits in earlier K2 observations

**4,064 predictions on 254 fields are fixed before the K2 test.** Both the original timing and a TESS-only refinement are included for each prediction. The [design](FLAGGED.md) tests both versions and both data quality selections against the same shifted controls. The [timing benchmark](BACKWARD.md) used a separate group of known planets.

## What was measured

All [917 TESS files](backfiles.csv) were available, providing 13,801,641 retained measurements. Of [256 fields](backcounts.csv), 254 produced eight dips and eight brightenings apiece. EPIC 201264302 and 201637175 yielded none. The [forecast table](backpred.csv) contains 2,032 dips and 2,032 brightenings. Its SHA-256 is

    e3ce0123fd922f111af7536c2cde9f9305d4b3d54eaf404cf67299829b5efd0c

The 61,198 windows in [part one](backwindows_a.csv.gz) and [part two](backwindows_b.csv.gz) cover 14,186 distinct trial and sector combinations. Times are BJD minus 2457000, with periods and widths in days. A positive sign denotes fading. The checks reconstruct the scores, timing offsets and both versions of the periods and epochs. Checks also require the listed sectors and the original two-sector support criterion. This verifies arithmetic and provenance. It does not establish that any event is planetary.

## What could mimic the highest-ranking dips?

| EPIC | Period (days) | Score | Windows | Evidence of contamination |
|---|---:|---:|---:|---|
| 210935498 | 1.18561 | 13.58 | 23 | 19 in one sector coincide with a previous detection |
| 210666756 | 1.04688 | 11.06 | 48 | [Changing overlap with deep dips](WRAP756.md) |
| 220204960 | 6.62084 | 9.70 | 7 | [Multiple eclipsing components](QUAD960.md) |
| 220598367 | 5.26846 | 7.94 | 10 | [Previously identified binary](SECONDARIES.md) |
| 210463428 | 2.62401 | 7.53 | 52 | [Broad waves repeating twice per trial orbit](WAVE428.md) |
| 220592745 | 4.93544 | 7.21 | 10 | [Bright comparison interval in the strongest event](WINGS219.md) |

The strongest brightening also falls on EPIC 210935498, with score 9.35 and period 1.18055 days. On this field the earlier pipeline reported a 1.18285-day signal at epoch 2500.46 in sector 44. Nineteen windows overlapping that report contribute 95.9% of the leading dip's sum. The other four windows in sector 70 score 1.35 together. A requirement for overlap in two sectors misses the source of almost all the score.

## Three complementary comparisons

* A [fixed orbital ratio and timing test](backaliases.csv) against [376 earlier pipeline entries](backcrossings.csv) matches four dip and one brightening forecasts on the original timing grid, with the same counts using the refinements. It tests for a subset of cycles that could intersect across a long time span. Many less stable alignments escape.
* A [window-by-window comparison](backoverlap.csv) counts only overlaps during the sectors covered by a report. Require at least three overlapping events in at least two sectors. For each forecast, choose the report accounting for the largest signed sum. It contributes at least half for 34 dips on seven fields, including five leading dips. No brightening meets this test.
* [Allowing contributions from a single sector](backdominant.csv) while retaining the three-event minimum raises that count to 35 dips, including six leaders. These tests ignore reports where the combined widths exceed 40% of the reported period. Overlaps alone do not prove a shared cause.

All of these forecasts remain in the planned K2 comparison. The earlier catalog information is public. The K2 flux for these fields has been kept separate from fitting and ranking the TESS signals.

## Reproduce

These commands recreate the compressed event table and comparisons without downloading observations.

    python backwindows.py
    python checkback.py
    python reportback.py
    python crossback.py
    python backdominant.py

To regenerate the TESS forecasts from the archive use a fresh checkout and run the following before retrieving the K2 products.

    c++ -std=c++17 -O3 twoscan.cpp -o twoscan
    python testback.py
    python backrun.py --fetch
    python checkback.py
    python backwindows.py --split

The next stage is run with python holdback.py. Once all available files are included, python auditback.py --pack creates compact result blocks and checks all the decisions from the individual measurements and the shifted maxima.
