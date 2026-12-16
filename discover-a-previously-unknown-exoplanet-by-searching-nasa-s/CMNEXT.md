# How to test the CM Draconis prediction in 2027

An independent observer could help distinguish several possible trajectories. The observables here are changes of order **one part in a thousand** in the total light of CM Draconis, TIC 199574208. The proposed object has no independent confirmation. These are predictions from the 2019–2024 TESS fits. The models share inputs and can all be wrong.

![Competing predictions for the morning of January 8 in California](cmjan.png)

**Update from the stellar geometry check** · [Six additional paths](#sensitivity-to-the-stellar-geometry) predict a wider range of possibilities. One that fits the past dips well predicts no future crossings in the interval tested. Keep the original comparison fixed.

## January 8 in California

* Try to cover **2 to 6 a.m. Pacific Standard Time**, or 10:00 to 14:00 UTC. All twelve [simpler fits](CMQUIET.md) predict a dip from roughly **3:40 to 4:02 a.m.** At 3:51 their estimated losses span 1,110 to 1,417 ppm. Two [flexible fits](CMJOINT.md) predict no dimming here. Two more predict a dip, as does the [original path](CMORBIT.md).
* All 17 solutions predict normal light relative to the local stellar baseline by 5:25 to 5:50 a.m. Use the full time series. A change of atmospheric extinction or intrinsic stellar brightness can imitate a difference between the two highlighted intervals. Some predictions start before the chart, so there is no guaranteed comparison before the dip.
* Near Berkeley, California, the target rises from about 20 to 51 degrees above the horizon during the plotted interval. It is about 32 to 35 degrees high in the shared interval. The Sun is below −18 degrees through roughly 5:51 a.m. The calculation ignores weather, obstructions and moonlight.
* The target moves appreciably each year. Its approximate position in early 2027 is RA 248.569°, Dec +57.171° in ICRS. Identify it by proper motion and check the field for neighboring sources. Short unsaturated exposures, nearby comparison stars of similar color and continuous coverage would help. Retain original time stamps and calibrations, and record the time standard, exposure duration and filter. A larger effect in another color or a flare needs a separate interpretation.

[Minute-by-minute predictions](cmjan.csv) · [Other common windows](cmnextwindows.csv) · [Geometric visibility at example locations](cmvisible.csv)

The shared windows require a predicted drop of at least 700 ppm in all twelve simpler fits and separation from a stellar eclipse. Their lengths count minute-grid samples. The earliest shared window is on January 7 at 21:24–22:08 UTC. Another spans February 4 at 20:08–21:15 UTC. Both favor some longitudes in Asia. The [individual events](cmnextevents.csv) include weaker predictions, partial eclipses and models that disagree. When projected silhouettes overlap during stellar eclipses the simple depth prediction is unreliable. No combination of these windows has a calibrated coverage probability.

## A prospective TESS check

[The NASA schedule](https://heasarc.gsfc.nasa.gov/docs/tess/sector.html) and the [MIT sector 118 page](https://tess.mit.edu/observations/sector-118/) place a potential visit in June 2027. A position calculation puts the target in camera 4, CCD 1. Sector 117 falls very close to the detector edge, around row 10. Planned [sectors and pixels](cmnextpoint.csv) do not guarantee a usable extraction.

I designate the simplest, coplanar aperture fit with neighboring cycles **plane_sap6** as the primary predictive comparison, chosen for low complexity and positive season tests. Its two sector 118 crossings are as follows.

| Star | Peak BTJD | Approximate UTC at Earth | Duration above 100 ppm | Peak loss |
|---|---:|---|---:|---:|
| 1 | 4581.19072 | June 24, 16:32 | 51 min | 1,443 ppm |
| 2 | 4581.53864 | June 25, 00:53 | 65 min | 1,387 ppm |

For that test keep this trajectory, size and timing fixed. Use the [sector 56 comparison](CMRESERVE.md) with the same baseline and rank against the other usable primary-epoch shifts in the visit. Require both dips to have positive depths and gains in both two-minute reductions, and the pair to rank first among at least ten usable dates. Treat lack of adequate sampling as inconclusive. Report the alternative models separately even if one fits better. This rule concerns photometry from TESS. An independent ground campaign would have a different error model.

## Reproduce

    python cmjanplot.py

To recompute the trajectories and visibility, also install the pointing package.

    python -m pip install tess-point==0.9.5.post1
    c++ -O3 -std=c++17 -shared -fPIC cmforce.cpp -o cmforce.so
    python cmnext.py
    python cmvisible.py
    python cmjan.py
    python cmjanplot.py

Time predictions use a one-minute grid. BTJD is barycentric TDB minus 2,457,000 days. UTC estimates include the Earth’s displacement from the solar system barycenter using the built-in Astropy ephemeris. Decimal places in the tables preserve the computation only. Modelling errors can shift an event by hours or remove it entirely.

## Sensitivity to the stellar geometry

I projected the six [eclipse-calibrated fits](CMRADIUS.md) to all 17 past visits forward for 19 conjunctions, from January 2027 into May 2028. The table gives the model loss of light at one instant in January, the end of the January event at 100 ppm, and both June peaks in **UTC**. All losses are in ppm. The time of the peaks depends on the assumed orbit. The observations have yet to happen.

| Stellar geometry and path | Jan 8 at 11:51 UTC (03:51 PST) | Jan 8 end UTC | June 24 peak UTC | June 25 peak UTC |
|---|---:|---|---|---|
| KY in plane | 1,244 | 12:13 | 16:31 | 00:51 |
| KY tilted | 0 | 11:37 | 16:28 | 00:48 |
| Martin in plane | 0 | 11:46 | 16:33 | 00:54 |
| Martin tilted | 1,184 | 12:00 | 16:27 | 00:46 |
| Morales in plane | 1,062 | 11:59 | 16:27 | 00:46 |
| Morales tilted | 0 | None | None | None |

The tilted Morales solution has **zero predicted loss throughout all 19 visits**. A tilted track can miss the projected stellar disks as the orbital plane changes. The other five still predict a pair in June, with the individual peaks separated by about eight hours and twenty minutes. Keep the prior January time series broad enough to record an earlier return to normal light. A single non-detection would challenge specific trajectories. Agreement counts across these related fits are not probabilities.

[Timing of each projected crossing](cmfuture.csv) · [All cycles including zero predictions](cmfuturecycles.csv) · [Original shared windows evaluated at their midpoints](cmfuturesamples.csv)

Run [cmfuture.py](cmfuture.py) after the earlier calculations and [the six fits](CMRADIUS.md). I use the stored six-component states and integrate with steps of 0.0125 and 0.025 days. Peak pointwise disagreement on the one-minute grid is under 0.23 ppm. This only checks numerical integration. Event boundaries, stellar activity and trajectory uncertainty are much larger concerns. Masking near stellar eclipses is essential. The four paths labeled consistent are the four geometries that gave close radii on the two stars in the earlier-path comparison. This is a descriptive subset and does not replace the original forecast.

## What happens if sector 26 is left out?

The [new orbit comparison](CMELLIPTIC.md) gives markedly different future predictions depending on the treatment of a single visit. Keep the original tests above. The following forecast is a way to distinguish the two sets of models using an observation of the same star on the same night.

![Forecasts from six fits with and six without the disputed sector](cmoptions.png)

On **January 8, 2027 from 03:19 to 03:57 PST** in California, all six paths fitted without sector 26 give a loss of at least 1,100 ppm on the two-minute prediction grid. For the six paths fitted to all visits, four give no drop and the other two stay below 960 ppm. The interval is a useful part of a longer observation. Measuring the return to normal light and a baseline is important. A target-only dip near the prediction in an independent light curve would be informative. There are many other plausible trajectories.

| Around 03:51 PST | All 17 visits, ppm | Without sector 26, ppm |
|---|---:|---:|
| KY, restricted shape | 0 | 1,280 |
| KY, flexible shape | 938 | 1,274 |
| Martin, restricted shape | 0 | 1,421 |
| Martin, flexible shape | 0 | 1,715 |
| Morales, restricted shape | 0 | 1,394 |
| Morales, flexible shape | 0 | 1,658 |

The orbit can tilt relative to the binary in **both** shape families. The four zero predictions result from missing the stellar disks. The TESS pass planned for June could be especially valuable. Without sector 26 the six updated solutions all predict a first peak June 24 between 16:31 and 16:47 UTC and a second June 25 between 00:52 and 01:14 UTC, rounded outward. With sector 26, the Martin and Morales paths again predict no dips at this conjunction. The two KY paths predict dips of different depths. The original dates in the earlier comparison above remain fixed.

I propagated all 36 selected states, including those with other visits left out, at steps of 0.025 and 0.0125 days. The largest discrepancy was under 0.25 ppm. The values shown are instantaneous on a one-minute grid, with every second point saved in the detailed table. I rejected times within 0.051 days of either nominal stellar eclipse. Times are approximate geocentric arrival times. No weather or observing availability is assumed.

[January and June curves for the twelve paths](cmoptionsgrid.csv) · [All paths and cycles](cmoptions.csv) · [Additional windows](cmoptionsdates.csv)

The additional windows favor agreement among all 36 correlated forecasts. Keep stretches of at least five samples with at least twelve models and within one of the maximum count above 700 ppm for that conjunction, outside the stellar mask. A missing date in that table can have a shorter useful interval. Counts are not probabilities.

    python cmoptions.py
    python cmoptionsplot.py

[Projection code](cmoptions.py) · [Figure code](cmoptionsplot.py)
