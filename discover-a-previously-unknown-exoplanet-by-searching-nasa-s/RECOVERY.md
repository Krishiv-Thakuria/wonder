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
