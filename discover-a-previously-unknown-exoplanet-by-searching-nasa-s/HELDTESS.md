# Reserved observations test 1,320 TESS predictions

**One prediction passed its primary statistical screen. The signal comes from the direction of a neighboring eclipsing star. No additional planet clears these tests.**

![Scores in the reserved sectors](heldtess.png)

The two searches use the same 60 stars and [612 reserved files](testfiles109.csv). There are 9,642,437 usable samples before masks. One search covers 0.72–25 days and the other covers 25–300 days. Each includes both dimming and brightening predictions. The shorter-period list was committed before the reserved download. The longer-period list was committed before evaluating those predictions, while the short-period checks were in progress. It reuses the split.

The plot shows predictions with enough coverage to be eligible. The vertical dashed line gives the rank-one threshold and the dotted vertical line gives the all-ranks threshold where it differs. The horizontal line marks the minimum after removing a sector or event. Light green indicates the rank-one region, darker green the all-ranks region. Remaining criteria include the prediction rank itself and a positive-event count for long periods. The thresholds come from separate comparisons of two search families. The scores are empirical statistics. They do not give the probability that a planet is present.

## Short-period test

The [720 forecasts](predictions109.csv) had 20,268 measurable windows in total. Of 360 dips, 323 had six windows and three sectors. Of 360 brightenings, 311 did. Six dips and two brightenings met the coverage, score and leave-one-sector-out rules. All six dips are from the L 98-59 field.

The 5.245883-day top dip in this field scored 5.18 in corrected and 4.71 in raw light across 19 windows in five sectors. Its worst score after removing one sector was 3.83. Of 8,192 shifted maxima using the first prediction of each sign on each host, 159 reached its weaker score. Using all ranks, 650 did. The prespecified maximum is 408. This is the only rank-one pass, and no signal passed the all-ranks comparison.

Before the reserved test, [TESS images and Gaia measurements](L98.md) implicated TIC 307210845, roughly 47 arcseconds from the target. All six forecasts align with multiples of its 1.04918-day eclipse cycle. They stayed in the test to measure how well a real contaminant can predict later dips.

Elsewhere the strongest dimming is TOI-1860 at 2.190004 days, rank two. Its weaker score is 3.35, falling to 1.17 after removing a sector. Of 24 measured windows, eight in sector 22 supplied most of the summed corrected signal. [Stellar rotation](STAR1860.md) is close to twice the proposed period.

[Design](SPLIT109.md) · [Every decision](held109.csv) · [Event measurements, gzip](events109.csv.gz) · [Shift maxima](shifts109.csv)

## Long-period test

The [600 forecasts](skiptrain.csv) yielded 1,694 windows. Only 129 of 300 dips and 130 of 300 brightenings had three measurable windows. The highest dip scored 2.62, also in the L 98-59 field. A brightening reached 3.93 using only two observations. No prediction met the basic criteria. The shifted rank-one and all-rank thresholds were 2.95 and 3.46, both below the minimum required score of 3.5.

For the eleven [unmasked comparison fields](skipmatch.csv), the top dip agreed with prior transit timing in nine. Eight of those nine had at least three measurable windows on the reserved dates and all eight met the basic rules. TOI-904 had just one usable window. Neither training timing miss met the basic rules. These comparison fields have known transits left in place. The recovery rate cannot be extrapolated to unknown planets of arbitrary depth and period.

[Design](SKIP.md) · [Every decision](skipheld.csv) · [Event measurements](skipevents.csv) · [Shift maxima](skipmax.csv) · [Controls](skipcontrolheld.csv) · [Control events](skipcontrolevents.csv)

## Reproduce

The offline checks reconstruct both sets of decisions from the fixed clocks, observed window contributions and recorded shift maxima. The full replay matched the separately streamed field results on all 1,320 predictions.

    python audit109.py
    python auditlong.py
    python plotheld.py

To repeat from public telescope observations, use the committed predictions and a clean checkout. Repeat the first command until all 612 files are available and no files are missing.

    python compact109.py test
    python hold109.py
    python audit109.py --pack
    python skiptest.py
    python auditlong.py
