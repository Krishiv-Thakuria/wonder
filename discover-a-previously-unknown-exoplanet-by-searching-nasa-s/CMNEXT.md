# How to test the CM Draconis prediction in 2027

An independent observer could help distinguish several possible trajectories. The observables here are changes of order **one part in a thousand** in the total light of CM Draconis, TIC 199574208. The proposed object has no independent confirmation. These are predictions from the 2019–2024 TESS fits. The models share inputs and can all be wrong.

![Competing predictions for the morning of January 8 in California](cmjan.png)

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
