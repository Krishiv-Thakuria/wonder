# Did the proposed planets in Kepler orbital gaps reappear?

**No.** The 312 predictions in [the previous release](CHAINLOCK.md) were set before retrieving the reserved quarters. Both signs fell short of the first score threshold on the new dates.

![Training and reserved scores for gaps in Kepler systems](chainresult.png)

The [test manifest](chainfiles_test.csv) contains 275 products with 915,990 clean observations. Of 7,953 [test windows](chainevents.csv.gz), 6,645 also have enough data for a separate [check against a more distant baseline](chainwings.csv). Windows can overlap across predictions.

| Forecast | Period (days) | Training score | Reserved score | Same sign in both reductions / usable |
|---|---:|---:|---:|---:|
| Top training dip, KIC 8613535 | 12.60609 | 5.37 | −0.27 | 7/12 |
| Top training rise, KIC 11442793 | 11.53426 | 5.92 | −1.69 | 5/13 |
| Best reserved dip, KIC 10187017 | 13.23943 | 4.32 | 2.37 | 7/11 |
| Best reserved rise, KIC 10925104 | 6.46678 | 3.86 | 2.70 | 31/51 |

Of 156 forecasts per sign, 148 dips and 153 rises have at least three usable test windows. The strongest dip on reserved dates was equaled or exceeded by [7,021 of 8,192 shifted survey maxima](chainmax.csv) after allowing both signs and both search widths. Its score drops to 1.57 when the strongest event in each reduction is left out.

As a descriptive check for a weak excess of dimming, I paired the test scores by star, proposed period slot and search width wherever both signs had at least three usable windows. I averaged the 146 dip-minus-rise differences within each star first. Only 22 of 49 stars favor dips. The mean difference is −0.07 with a standard error of 0.13 across stars. This does not rule out planets that fail to transit, weak dips, or orbital spacings missed by the [two timing equations](CHAINS.md).

[Full table](chaintest.csv). To repeat the arithmetic and redraw the figure offline, run

    python chaincheck.py --test
    python chainresult.py

To remeasure from [the training procedure](CHAINLOCK.md), first check the prediction hash there, then run

    python chainfetch.py test --cloud
    python chainhold.py
    python chaincheck.py --test
    python chainwings.py
    python chainresult.py
