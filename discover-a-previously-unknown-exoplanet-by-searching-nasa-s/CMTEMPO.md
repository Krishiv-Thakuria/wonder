# Do the transit durations follow the stars' changing speeds?

**Mixed evidence.** The two dips in a visit often fit better with the predicted duration assigned to each star than with the durations exchanged. However, a common 50-minute duration frequently does about as well. The largest discrepancy occurs when the object and a star would move across the sky almost together.

## Fourteen pairs of short crossings

For each pair I held the epoch, depth and profile of each transit fixed. I stretched or compressed it in time to give it the other star’s predicted width. I also tried a common 50-minute width. Width means the span at half the peak dimming. I used two-minute observations around each prediction, allowing a separate robust straight baseline for each event. Scores are summed improvements over those baselines. Larger is better.

| Model in aperture light | Predicted | Exchanged | 50 minutes | Pairs favoring prediction over exchange |
|---|---:|---:|---:|---:|
| [Original](CMORBIT.md) | 563.9 | 509.0 | 532.9 | 9 of 14 |
| Original, omit visit | 371.4 | 335.8 | 354.6 | 8 of 14 |
| [Coplanar](CMQUIET.md), omit visit | 423.5 | 399.0 | 427.7 | 9 of 14 |
| Tilted, omit visit | 457.7 | 418.4 | 457.5 | 7 of 14 |
| Free distance, omit visit | 430.1 | 405.4 | 438.7 | 8 of 14 |

The original model used 13 pairs when it was fitted. Its first row therefore has an advantage. For the omission rows I used fits that excluded that visit. For the original family the sector 56 prediction was already made without that visit. All tests here are retrospective.

Among the 16,384 possible pairwise exchanges, the fraction equaling or beating the predicted total ranges from 0.131 to 0.258 in the omitted fits across aperture and corrected light. That is a sensitivity check, since exchanging widths is not a physical null hypothesis. Allowing each duration to vary freely from 20 to 110 minutes at its fixed center gives little rank correlation with the prediction. One poorly timed center can bias a duration estimate.

All 28 model crossings in these pairs put the star and proposed planet in **opposite projected directions**. The coplanar omitted fits have relative speeds between 82 and 128 km/s. Slower events in the early observations give a useful additional check.

## Four early windows with slower projected motion

I tested the three simpler trajectories with each visit omitted, two reductions and two treatments of repeating binary phase. This gives 12 comparisons per window on the same exposures. I allowed a local line and used the [existing longer windows](CMJOINT.md).

| Sector and window | Coplanar relative speed | Predicted half-maximum width | Comparisons favoring prediction over 50 min |
|---|---:|---:|---:|
| 24 | 42 km/s | 132 min | 10 of 12 |
| 25 | 55 km/s | 101 min | 12 of 12 |
| 26, earlier | 2.6 km/s | 309 min | 0 of 12 |
| 26, later | 65 km/s | 86 min | 9 of 12 |

In the earlier sector 26 window, the three trajectories predict widths from 299 to 331 minutes. All yield negative improvements, between −41.1 and −28.7. Compressing them to 50 minutes gives +7.8 to +11.5. **The short comparison does not establish a real 50-minute transit.** The assumed trajectory predicts very different geometry. Velocity varies substantially during this crossing and the reference coverage is one-sided. Sector 24 also lacks a pre-event baseline in one solution. In the later sector 26 window the comparison can favor the longer duration while both models fit poorly.

[Individual short events](cmtempo.csv) · [Pairwise checks](cmtemposcore.csv) · [All longer comparisons](cmtempolong.csv)

Run `python cmtempo.py` to reproduce the short-event summary. For a full check from the TESS files, run the following.

    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmtempo.py --full
    python cmtempolong.py
