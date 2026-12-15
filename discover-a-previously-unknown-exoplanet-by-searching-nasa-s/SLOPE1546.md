# Why a strong signal on KOI-1546 fails as a new planet

![Two broad minima and a link between brightness slopes and timing](slope1546.png)

**Reject the 1.82325-day trial as a new planet.** The shorter variation was previously detected. The star's changing brightness can also predict much of the measured variation in the timing of the catalog eclipse. We do not establish a single physical cause of that timing variation.

## A signal seen twice per trial orbit

The [first-ranked training dip](peak1546.csv) outside the masked 0.91757-day eclipse on KIC 5475431 scores 19.02 at 1.8232475 days. Of the 266 usable windows, 240 dim in both products. Halfway between those times, 233 of 263 windows also dim in both products, scoring 18.35. The [complete phase curve](fold1546.csv) shows two broad minima with almost continuous modulation.

The [Kepler threshold crossing tables](https://exoplanetarchive.ipac.caltech.edu/docs/API_tce_columns.html) include a 0.911694-day detection at BKJD 131.809 in quarters 1–12. Extrapolating that fit, all 800 nominal centers of the longer-period trial between BKJD 131 and 1590 overlap this sequence within half the sum of the two reported widths. This counts predicted centers, including unobserved dates. The [four archive deliveries](beattce.csv) give 638 rows on the 76 stars considered in the [timing search](BEATS.md).

The catalog permits KOI-1546.01 as a candidate, while [Santerne et al. 2016, Table 1 and Appendix A.33](https://www.aanda.org/articles/aa/pdf/2016/03/aa27329-15.pdf#page=23) classify it as a contaminating eclipsing binary. This is a separate caution about interpreting the 0.91757-day eclipse as a planetary clock.

## Can brightness changes predict apparent timing shifts?

Using 30,982 training measurements outside the primary mask, the strongest corrected-flux Lomb–Scargle peak over 0.3 to 5 cycles per day is at 0.911700 days. Its frequency difference from the eclipse frequency corresponds to 142.56 days. That is near the published 144.94-day timing cycle, with a difference much larger than the formal timing uncertainty. The frequencies are not identical.

For each published [Holczer et al. timing](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J%2FApJS%2F225%2F9), fit a line to the flux from 0.10 to 0.19 days on either side of the expected center. Require at least three samples per side. Of 845 usable training events, the slope and observed timing residual have correlation −0.708. All eleven quarter correlations are negative. A fading background tends to coincide with a later measured center.

Predict the residual from the local slope with a straight line learned on the other ten quarters. Repeat with the raw channel and the corrected local brightness level as separate predictors. Fit the 144.94-day amplitude with a sine, cosine, offset and trend.

| Predictor | Timing error, RMS minutes | Remaining cycle amplitude, minutes |
|---|---:|---:|
| Other quarters' mean for error, original series for amplitude | 1.82 | 1.53 |
| Local slope, corrected light | 1.30 | 0.24 |
| Local slope, raw light | 1.30 | 0.24 |
| Local brightness level | 1.86 | 1.61 |

The prediction tests generalization between quarters. The published timings and local slopes come from the same telescope. Correlation cannot distinguish measurement bias, stellar surface structure and physical timing changes.

## Direct eclipse fits

On 716 events with at least three samples on either side within 0.075 days, construct a symmetric eclipse template by pooling the other quarters and removing each local slope. Scan offsets over ±25 minutes in 0.05-minute steps, fitting the depth and local baseline. A flat baseline gives a 6.83-minute cycle amplitude and four fits hit the bounds. Subtracting the externally measured slope gives 2.57 minutes. Fitting a free slope together with each eclipse gives 1.62 minutes, close to the catalog value of 1.58 minutes on these same events. Thus the empirical slope prediction reduces the timing residuals, but a conventional linear baseline still leaves a timing cycle.

The original search retains this field, including all trials, for the six-quarter test. No reserved light curves were used here.

## Reproduce

[Training files](beat5475431_train.csv) · [Both trial phases](half1546.csv) · [Timing and slope measurements](slopes1546.csv) · [Direct fits](refit1546.csv)

The first four commands work offline. The remaining commands use the original timing catalog, Kepler light curves and threshold crossing archive.

    python slope1546.py --offline
    python refit1546.py --offline
    python plot1546.py
    python beattce.py --1546
    c++ -std=c++17 -O3 beatgrid.cpp -o beatgrid
    python beattime.py --fetch
    python slope1546.py --fetch
    python refit1546.py
    python beattce.py --fetch
    python beattce.py --1546
