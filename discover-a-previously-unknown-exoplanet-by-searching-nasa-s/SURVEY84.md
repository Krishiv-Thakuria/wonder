# Does either TESS lead stand out across 84 stars?

**TOI-1438 stands out in the original 30-star sample. Neither it nor TOI-6257 beats the shifted maxima in the expanded 84-star search.** The difference matters because the fields have very different noise. Every shifted maximum for dips across the 84 stars belongs to a single field, TIC 391903064. It has strong signals of both signs.

The [earlier test](TOI1438.md#how-often-does-a-whole-randomized-survey-score-this-high) required a period close to a simple ratio with an existing period. Here we allow 0.75 to 25 days across the [original sample](COMPARE32.md) and the [additional fields](EXTRA54.md) with only selected frequencies close to catalog harmonics excluded. Recompute both unshifted maxima for every field. All 168 agree with the old scores, periods and epochs to 0.000002. Then run 32 complete searches with each sector shifted circularly, using the same fractional rotation for all widths and all stars sharing that sector. Differences in time coverage mean the shifts in seconds can differ.

| Comparison | TOI-1438, score 7.643 | TOI-6257, score 7.348 |
|---|---:|---:|
| Shifted peak of either sign on that star reaches the observed dip | 0/32 | 0/32 |
| Peak of either sign in its original group reaches the dip | 0/32 in 30 stars | 32/32 in 54 stars |
| Best dip among 84 reaches the observed dip | 32/32 | 32/32 |
| Best dip among 84 after requiring a one-point advantage over brightenings | 9/32 | 11/32 |

The last line is a sensitivity check, chosen after seeing initial results. The largest shifted dip in the first 30 fields scores 7.466. The corresponding shifted dip maxima for the full set range from 10.300 to 13.038. Even zero out of 32 has a plus-one estimate of 1/33. We cannot use these counts to assign planet probabilities. Rotation can break real systematic timing or introduce artificial discontinuities, and this survey reuses previously selected data.

## Which unshifted dips beat both signs on their own star?

Five fields have an unshifted dip stronger than their unshifted brightening and every shifted peak of both signs. The same statistic calculated with each shifted trial in turn gives zero to three such fields. This suggests coherent variability in the data, with sources including previously detected signals.

| Star | Days | Follow-up |
|---|---:|---|
| TOI-1630 | 4.57382 | [Existing pipeline signal](TOI1630.md) |
| TOI-1408 | 2.38131 | [Existing pipeline signal](TRIGGERS.md) |
| TOI-1438 | 2.46177 | [Promising inner dip](TOI1438.md), below the stricter held threshold |
| TOI-6257 | 11.66745 | [Repeats in separate-date fits](TOI6257.md), failed original held test |
| TOI-699 | 23.28128 | [15 windows on other dates](outcome84.csv) give corrected −0.06 and raw −2.27, failing to support the dip |

[All peaks](rotated84.csv) · [Per-field counts](counts84.csv) · [Group comparisons](groups84.csv) · [Sensitivity to the opposite sign](maxima84.csv)

## Reproduce

The first command rebuilds the counts from the published peaks and checks the unshifted results. To regenerate the peaks, start from a clean checkout. Allow several GB for the two-minute light curves and several hours of CPU time. Run the commands below in order, retrying missing downloads.

    python counts84.py
    python compare32.py fetch
    python extended.py
    c++ -std=c++17 -O3 family.cpp -o family_scan
    python shared84.py 32
    python survey84.py 32
    python counts84.py
