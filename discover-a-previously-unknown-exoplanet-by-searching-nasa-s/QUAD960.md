# When two binaries imitate a single planet

![Two eclipse sequences lined up with one trial period](quad960.png)

EPIC 220204960 is a [known quadruple system with two interacting eclipsing binaries](https://academic.oup.com/mnras/article/467/2/2160/2929274). Its [top dip in our TESS search](quadpeak.csv) has a period of 6.620836 days. All seven measured windows dimmed, scoring 9.70 together. It should be rejected as an additional planet.

## What produced the high score?

I reran the TESS search with its original masks. Then, without those masks, I looked for deep dimmings in the same light curves. Compare the mean in a 0.092-day central window against means in two neighboring windows, interpolating the baseline. Advance by three minutes. Require at least 2,500 ppm depth in both raw and corrected flux, adequate coverage and at least 135 grid steps between peaks. Of 16 events, 15 have another event within 0.12 days of a 13.27 or 14.42-day separation.

| Trial cycles | TESS sectors | Matching separation | Combined score contributions |
|---|---|---|---|
| 3, 5, 7 | 42, 43 | 13.27 days | 4.49, 4.50, 4.50 |
| 115, 116 | 70 | 14.42 days | 4.50, 4.50 |
| 6, 117 | 43, 70 | No matching window | 1.20, 1.98 |

Cycles 115 and 116 align with distinct deep events. Each has its own partner roughly 14.42 days later. This does not require the two cycles themselves to be 14.42 days apart. The calculation uses within-season spacing and does not assign particular components of a binary to primary or secondary eclipses.

Five search centers lie within 64 minutes of a paired deep event. The overlap criterion is half the sum of the two window widths, about 134 minutes. The five account for 87.6% of the summed signed contributions. The two remaining windows score 2.25 together. The plotted depths are in parts per thousand of the measured flux. Individual contributions to the search are clipped at 4.5, so equally tall bars can have different physical depths.

This diagnostic used TESS photometry alone and leaves the [registered K2 test](FLAGGED.md) unchanged. Association by timing is not an independent measurement of source position. Thresholds were selected during inspection of this field.

[Deep events](quadevents.csv) · [Event pairs](quadpairs.csv) · [Trial windows](quadpred.csv) · [Individual matches](quadmatch.csv)

Run the first two commands offline. The other commands fetch the three TESS products and repeat the measurements.

    python quad960.py --offline
    python plotquad.py
    c++ -O3 -std=c++17 twoscan.cpp -o twoscan
    python quad960.py --fetch
