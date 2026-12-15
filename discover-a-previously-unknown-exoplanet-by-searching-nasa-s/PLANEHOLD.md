# One TESS prediction passed. Whose signal is it?

**The passing signal recovers a previously reported candidate on TOI-4572.** The catalog and pipeline lists I used at the start did not identify it. A period and epoch comparison to [Yohann Tschudi’s survey, section 6.1.3 and the candidate table](https://arxiv.org/pdf/2607.23781#page=19) did.

I tested [360 forecasts](PLANELOCK.md) against 4,186,249 cadences from [265 separate sectors](planefiles_test.csv). These give [11,656 event measurements](planetestevents.csv.gz). Three dimming predictions passed the basic cuts, all on TIC 154940895. None of 180 brightening controls did. Only one survived the [full statistical rule](PLANE.md).

| Period in days | Test windows | Weaker score | Field maxima reaching it out of 16,384 | Adjusted tail fraction |
|---|---:|---:|---:|---:|
| 2.449589 | 36 | 3.876 | 14 | 0.0275 |
| 4.899171 | 20 | 3.546 | 42 | 0.0787 |
| 9.798482 | 10 | 3.672 | 27 | 0.0513 |

The [comparison](planetest.csv) includes every dip and rise. All three periods pick up the same series of transits. The [shifted tail](planetesttail.csv) preserves the most extreme comparison scores. These tests control the stated family of forecasts under the phase-shift approximation. They cannot determine whether a signal is new.

## Every other predicted event

Tschudi reported a candidate designated TOI-4572.03 in that paper at 4.899196 days, epoch BTJD 2461.3439. I classified each [window at the passing period](plane4572.csv) by its separation from those published midpoints. All odd cycles in the frozen forecast fall within 11 minutes of the published events. Every even cycle is over 58 hours away. This comparison uses the literature after running the test.

| Dates | Timing | Windows | Positive corrected | Corrected depth (ppm) | Raw depth (ppm) |
|---|---|---:|---:|---:|---:|
| Search | Published transit | 30 | 27 | 682 ± 109 | 656 ± 120 |
| Search | In between | 29 | 21 | 349 ± 125 | 347 ± 135 |
| Reserved | Published transit | 19 | 17 | 698 ± 147 | 719 ± 155 |
| Reserved | In between | 17 | 7 | 77 ± 184 | 71 ± 189 |

These are unweighted means and event scatter standard errors, separate from the [standardized scores](plane4572summary.csv). The apparent extra dip in between the published events weakens considerably on the reserved dates. This is an independent analysis of overlapping TESS observations, with no evidence here for an additional planet at half the period.

## Other results

TIC 273985865 at 29.61972 days scores 5.705, the largest held dip. It has three usable events against a minimum of four. The [previous pipeline comparison](planepredtce.csv) already matched a TESS trigger. The remaining highest scores outside these two systems are TOI-1347 at 3.59183 days and TOI-4156 at 1.17736 days. Neither reaches the required score or the survey-wide cutoff. An independent observing period would be needed for further investigation.

## Reproduce

Offline, run

    python planeaudit.py --test && python plane4572.py

To retrieve and score the test data directly, follow [the training instructions](PLANELOCK.md), keep the frozen predictions, then run

    python planesample.py test
    python planeeval.py --test
    python planeaudit.py --test --pack
    python plane4572.py
