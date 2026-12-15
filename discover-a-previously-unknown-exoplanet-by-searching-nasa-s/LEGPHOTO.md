# No convincing transit at the HD 156668 velocity timings

I tested the [published predictions](LEGRESULT.md) against [five TESS sectors](legfiles.csv), with 67,012 clean two-minute samples before local clipping. The velocity result was already below its survey threshold. This separate test gives no reason to promote it.

* The Keck-only prediction has just two usable events at a width of 0.16 days. No width has the required three. The combined prediction has four usable events and no positive combined dip score. At 0.16 days the corrected depths in chronological order are −47, −29, +24 and −61 ppm.
* Of 2,050 timing predictions including two central estimates, 1,766 have sufficient data at one or more widths. The strongest dip (index 2019) gives 3.109 over three events. The strongest rise gives 2.943. Of 4,096 randomizations, 2,667 have an equal or higher maximum than that best dip. The 99th percentile is 4.220.
* I put a synthetic 0.16-day transit into both flux series before clipping, sampling every 16th timing in the velocity bank. **107 of the 111 covered trials at 250 ppm were detectable.** Many smaller signals escape. These injections check a specified timing taking the best of four widths against the original full-search threshold. They do not measure blind discovery completeness.

| Added loss in ppm | Timings tried | Sufficient coverage | Pass |
|---:|---:|---:|---:|
| 0 | 128 | 111 | 0 |
| 100 | 128 | 111 | 5 |
| 250 | 128 | 111 | 107 |
| 500 | 128 | 111 | 111 |

The fit uses a trapezoid on a quadratic or straight line at a ten-minute grid spacing, with the original two-minute measurements. I normalized each depth times the square root of its template information by a robust scatter within sector and duration and clipped to ±4.5. I drew one random fraction of a cycle per sector, shared across all forecasts, before maximizing across both signs, timings and widths. I required three positive events in both reductions, linear scores of at least two and an adjusted tail fraction below 0.01.

This does not exclude a nontransiting planet, a smaller object, a different transit shape or a signal outside the local timing model. The velocity signal also remains compatible with stellar activity or chance.

## Reproduction

Run `python legoptcheck.py` offline for the recorded nominal and winning [windows](legwindows.csv), [scores](legoptical.csv), [randomized maxima](legoptmax.csv) and [injections](leginject.csv). The full search from MAST uses the README dependencies and a C++17 compiler.

    python legphoto.py
    c++ -O3 -std=c++17 planeshape.cpp -o planeshape
    python legcross.py && python leginject.py && python legoptcheck.py
