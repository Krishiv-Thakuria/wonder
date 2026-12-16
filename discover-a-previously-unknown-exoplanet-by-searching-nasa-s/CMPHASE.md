# Compare the same stellar phases on other days

If the light drop comes from the way these two stars line up, similar dips should appear when the same geometry recurs about 30 hours later. I moved the **original pair of predicted times** in each later visit by whole binary periods. Of 105 usable dates, seven were the original predictions and 98 were other opportunities in those sectors.

![Ranks at the original dates and on other binary cycles](cmrankplot.png)

The original pair ranked first for average dimming in six of the seven sectors. In sector 84 the pair ranked second. Scoring only the less pronounced member of each pair also gives six first places. The exception changes to sector 76, where a bright spike overlaps one prediction. Its weaker member shows essentially no dimming.

This is evidence against a feature that recurs identically every binary orbit. Evolving starspots, flares, long-lived correlations between sectors or instrumental behavior over weeks could violate the comparison assumptions. The comparison was designed after seeing these observations. The [earlier reserved test](CMTEST.md) and [pixel analysis](CMPIXEL.md) use the same photons. The [longer problems](CMLONG.md) remain.

## Calculation

I returned to the reverse prediction, rank one at zero offset, from the [original search](CMDRA.md), without using the later trajectory fit. I required both crossings on the same shifted schedule, both outside stellar eclipses and at least 14 usable samples within the projected 0.210 solar radius corridor for each crossing. At least 25 points were needed to fit each robust sideband line. For each member I used the smaller of the two reductions' median flux deficits. See [all opportunities](cmphase_events.csv) and [the ranks](cmphase_ranks.csv).

Assume that the eligible cycle is interchangeable with others in the same sector and that choices are independent between sectors. Convolution of the seven discrete uniform ranks gives 133,660,800 possible combinations. Only eight have a rank sum as low as the observed eight for pair means. For the weaker member, 36 have a rank sum at most nine. Multiplying both fractions by 216 original variants and two summaries gives 0.000026 and 0.000116. The largest adjusted values after dropping any sector are 0.00045 and 0.00181 respectively. These are conditional diagnostics. They do not account for selecting this system, earlier investigations or designing the check after inspection. They are not the odds of a false discovery.

[Rank calculations and leave-one-out results](cmphase_test.csv)

    python cmphasecheck.py --saved
    python cmrankplot.py

To repeat from the MAST light curves, run the following commands.

    python cmdra.py test
    python cmphasecheck.py
    python cmrankplot.py
