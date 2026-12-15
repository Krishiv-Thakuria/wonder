# How strongly do the two leads stand out on their own stars?

**TOI-1438 and TOI-6257 rank third and fourth among dimmings after accounting for variation in each star's search scores.** The two stronger results were [previously flagged by detection pipelines](TRIGGERS.md). This comparison helps prioritize follow-up. It is retrospective, based entirely on the [same searches](SURVEY84.md), and cannot establish the significance of either proposed planet.

![Identical search scores before and after scaling by the scatter of each star's peaks](local84.png)

The four rows are selected dips. The gray points show the best result of either sign, on any of 84 stars, for each of the 32 whole-survey rotations. Shading spans their range.

## Why scaling matters

TIC 391903064 supplied the strongest dip in every shifted survey. A raw score that is routine on one variable star can be unusual on a quieter star. Removing the noisiest star would change the sample. Instead, keep every star and give both signs and every rotation the same role when estimating scale.

For each star, take all 66 maximum scores, one for each sign and each alignment including the original. Subtract their mean and divide by the sample standard deviation. Then take the maximum over all 168 signed scores in each shifted survey. The resulting scores are distances among peaks, with no assumption of Gaussian tails. The following table counts how many shifted survey maxima reach the indicated real dip.

| Scale chosen for each star | TOI-1438 | TOI-6257 |
|---|---:|---:|
| None | 32/32 | 32/32 |
| Mean and standard deviation | 1/32 | 1/32 |
| Median and 1.4826 times median absolute deviation | 2/32 | 2/32 |
| Mean and standard deviation of log scores | 1/32 | 1/32 |

With mean and standard deviation, a shifted brightening on TIC 149349867 in rotation 25 exceeds both leads. The best four actual dimmings are TOI-1408 at 2.38131 days, TOI-1630 at 4.57382 days, TOI-1438 at 2.46177 days and TOI-6257 at 11.66745 days. Two brightenings also outrank both leads. This is a reason to preserve both signs in the comparisons.

With only 32 rotations, one exceedance gives a plus-one fraction of 2/33, or about 6%. There are multiple plausible ways to scale the scores and this question arose after seeing the original results. That fraction cannot be interpreted as a calibrated false alarm probability. The [TOI-1438](TOI1438.md) and [TOI-6257](TOI6257.md) reports retain their earlier failed tests and limitations.

[All scores](local84.csv) · [All survey maxima](localmax84.csv) · [Input peaks](rotated84.csv)

    python local84.py
    python localplot.py
