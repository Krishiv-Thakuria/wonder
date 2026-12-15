# Connecting isolated dips across missed orbits

Can widely separated transit-like events predict dimming in other months? The previous [60-star search](SPLIT109.md) stops at 25 days. This experiment uses the same sector split, exploring 25 to 300 days. Some test sectors have already been seen in the other searches, especially around short-period forecasts. This is a new test of fixed long-period predictions on existing observations. It is not an untouched sample.

## Method

Each eligible pair of dips on a star gives a finite list of trial periods. For example, two events 360 days apart could be four cycles of 90 days or five cycles of 72 days. A viable period should also account for dates between the pair and before or after it. All covered dates count, including observed misses. Dates with no adequate observations count neither way.

* Mask catalog transits. For each training sector use [the original local contrast](scan109.py) on a 12-minute grid at durations of 0.06, 0.10, 0.16, 0.25, 0.38 and 0.55 days. This ranks depths in units of robust sector scatter, clipped at ±4.5 per product per event.
* Retain up to 72 local peaks per width and sign where the weaker absolute score in the chosen direction reaches 2.15. Require at least 1.45 durations between peaks. Consider every pair of seeds and all compatible integer cycle counts. For an assumed circular central transit, the approximate duration in days is `0.0756 R (P/M)^(1/3)`, with stellar radius and mass in solar units and orbital period in days. Search from 0.28 to 1.65 times this reference duration.
* Require three windows with the chosen sign in both raw and corrected flux. Drop each product's strongest contribution and divide the remaining signed sum by the square root of the remaining number of measurable windows. Use the lower score. This step downweights single outliers, with no statistical interpretation of the resulting training ranks.
* Take up to 256 hypotheses per duration and sign in score order for grouping. Keep five per sign overall. Skip a trial if at least half as many centers as in the smaller prediction set lie within 0.7 of the longer duration of an already selected sequence. This is approximate and some aliases remain.

## Catalog controls

For the eleven fields with a reported transit in the 25 to 300 day interval, leave all such sequences in the data. The remaining catalog masks stay in place. A match needs period agreement within 0.1% and overlapping transits at the predicted dates nearest BTJD 1400, 2700 and 4000. These reference epochs measure accumulated timing error, independent of local coverage.

The top dip matched in nine fields. The two misses are TOI-715 and TOI-2091. The top brightening had roughly the correct period in seven fields but never matched the transit phase. A deep dip in a comparison window can generate an artificial brightening. The [control table](skipmatch.csv) lists every rank in each direction. The 4,843,848 trials that reached the coverage and sign cut in the control search include near-duplicates.

## Prediction test

Keep periods, epochs and widths unchanged on the reserved sectors. Require three windows positive in both products, a weaker score of at least 3.5 and a weaker score of at least 2 after strongest-event removal. For every test clock keep the same number of observations in each sector. Translate the predicted windows around a circular list of usable centers, with the same fractional shift for all stars, signs and durations in a sector. Compare with 8,192 shifted maxima over all test clocks with at least three measurable windows. At most 408 can meet or exceed the observed score. Use a rank-one family for the top clock of each sign and a second family including all ranks. Catalog controls are excluded from both maxima. A passing prediction still needs source, catalog, variability, ephemeris and independent checks.

## What the training data produced

Across 60 fields, 20,349,219 pair and cycle combinations met the minimum event and sign requirements before grouping. The [600 fixed predictions](skiptrain.csv) include 300 dips and 300 brightenings. TOI-218 has the top score for both, a 44.7444-day dip and a 25.0702-day brightening with scores 7.11 and 8.28. The former is based on only four windows.

A [timing comparison](aliasesskip.csv) with earlier pipeline detections found two dimmings compatible with integer multiples. TOI-1215 has a 46.10196-day trial which can overlap every other event of the 23.0514-day pipeline detection. TOI-7391 has a 237.11944-day trial near 16 times the 14.8219-day detection. A brightening has a partial coincidence. The original [comparison](identify109.py) limits numerator and denominator to 16 and 4. A timing match is a warning and does not show that the earlier signal caused the new one. These rows stay in the test.

## Reproduce

From a clean copy run the first command for the offline clock and control checks. The synthetic check compares all 736 retained rows with a Python enumeration, recovers the injected 89.375-day orbit and counts the observed miss. Full replay requires the [training files](trainfiles109.csv) and the published split.

    python checkskip.py
    c++ -O3 -std=c++17 skipcycles.cpp -o skipcycles
    python simskip.py
    python compact109.py train
    python skipcycles.py --controls
    python skipcycles.py
    python checkskip.py
    python skipreplay.py

The independent center enumeration in skipreplay.py recovered the counts and scores of all 600 predictions from [4,127 windows](skiptrain_events.csv). It also recovered all 110 control scores from [997 windows](skipcontrols_events.csv). A single observation may contribute to multiple windows and predictions.

[Results on the reserved sectors](HELDTESS.md) include all controls and both directions.
