# How often does the search find a signal like this?

I repeated the [wide period search](UPDATE.md) on the first 120 [quiet fields](SWEEP.md) with both historical and recent two-minute measurements. 95 met the coverage requirement. For each I ran four searches using the same trial periods relative to time span, box durations, clipping threshold, and running median as for the TOI-4298 field. There is no 28.896-day mask for these stars. The observing times, background stars and activity differ, so this sample is a comparison and cannot give an exact false alarm probability.

## Signals already present

Of 95 stars, seven scored at least 13.22 on dimming and six did so on brightening. The reference field had a 13.22 dip and 7.31 brightening, a difference of 5.91. The largest dimming advantage here was 4.26. Two stars exceeded 5.91 in the opposite direction. The difference was chosen after inspecting the first results, and is a diagnostic only. Some of the largest scores are associated with [stellar waves](SWEEP.md).

## Synthetic signals

I subtracted a trapezoid from the corrected flux before binning or detrending. Each star received a reproducibly randomized epoch, with the same phase for both depths. The period was 9.99498949 days, total duration 0.23076 days and ingress 11% of that duration. I counted a recovery when the top period was within 0.1% and the timing error remained below 0.115 day across the observing span.

| Added depth | Period and timing recovered | Peak score ≥ 13.218643 |
|---|---:|---:|
| 100 ppm | 33/95 | 15/95 |
| 266 ppm | 91/95 | 89/95 |

A large peak can come from a different period. These tests measure the recovery of one specific transit shape after the original data processing. They cannot test how the telescope pipeline, crowded pixels or a new target sample would affect sensitivity. [All 380 scan results](recovery120.csv)

```sh
python sweep.py batch.tsv 120
mkdir -p prior
(cd prior && python ../retrieve_old.py 0 120)
python calibration.py 0 120
python recover_report.py 0 120
```

The searches can take tens of minutes and resume by star. Use the same directory for the recent observations and the parent of prior.

## Second group

I kept the 5.91 score difference fixed for [the next 64 fields](recovery240.csv) with historical coverage among rows 121–240. Four have dimming peaks and five have brightening peaks at least 13.218643. The largest dimming advantage is 3.31, while one brightening exceeds the threshold for the difference. Over both groups, zero of 159 exceed the reference difference toward dimming and three exceed it toward brightening. The asymmetry statistic alone cannot establish a planetary origin.

At 266 ppm, 53 of 64 recover the injected period and timing. At 100 ppm, eight do. The TIC 160191930 field recovers only the deeper injection. Without injections its strongest peak here is 8.8315 days with score 6.82. The shorter 9.0868-day transit template from the separate joint search did not win this scan.

Repeat the commands above with sweep limit 240 and replace each range 0 120 with 120 240.

## Rows 241–360

[Another 53 comparison stars](recovery360.csv) gave three dimming and three brightening peaks above the reference dimming score. No difference reached 5.91 in either direction. The largest dimming advantage was 4.87. Only 28 of 53 recovered the 266 ppm injection and none recovered the 100 ppm injection. Describing the entire search by the initial, quieter group's recovery rate would substantially overstate sensitivity.

Use sweep limit 360 and range 240 360.

## Full sample

The [last 59 fields](recovery480.csv) give only nine recoveries at 266 ppm and zero at 100 ppm. Use sweep limit 480 and range 360 480. Run `python calibration_all.py` to aggregate all four tables.

| Tested fields | 100 ppm recovered | 266 ppm recovered |
|---:|---:|---:|
|95|33|91|
|64|8|53|
|53|0|28|
|59|0|9|
|271 total|41|181|

Across 1,084 scans, 16 unmodified fields reach the TOI-4298 dimming score and 17 reach it for brightenings. None reaches its 5.91 score gap in favor of dimming. Four reach that gap in favor of brightening. The comparison fields have different noise, brightness, sky positions and observing spans. The gap is an exploratory diagnostic and does not provide a calibrated confidence level.
