# Can the choice of stellar properties explain the first weak visit?

Sector 15 is the earliest TESS visit with two observable predictions. It was visible during discovery but **none of the 18 fits** from [the stellar geometry comparison](CMRADIUS.md) used its light curve to determine the outer orbit. These are extrapolations to earlier times on a previously seen field.

## Both intervals together

I used the raw 30-minute QLP measurements, removed the neighboring binary cycles and integrated the predictions across the actual exposures. The aperture scale from the deep stellar eclipses was 0.872. The first window has 14 measurements and the second has 11. Gains give twice the reduction in robust loss relative to a separate straight line in each window. A negative value means that using the prediction made the fit worse.

| Fit to two-minute observations | Strongest predicted first dip, ppm | First gain | Second gain | Total gain | Total when sector 26 is left out of the fit |
|---|---:|---:|---:|---:|---:|
| KY in plane | 1,292 | −7.31 | 0.91 | −6.40 | −8.43 |
| KY tilted | 432 | 0.20 | 2.38 | 2.59 | −10.38 |
| Martin in plane | 391 | 0.28 | 1.76 | 2.04 | 1.97 |
| Martin tilted | 307 | 0.37 | 2.38 | 2.76 | −4.12 |
| Morales in plane | 1,284 | −5.76 | 0.75 | −5.01 | −8.20 |
| Morales tilted | 730 | −0.86 | 2.10 | 1.23 | −8.59 |

The tilted fits can avoid predicting a deep first dip here. **That depends on including sector 26** in the two-minute fits. The only model still gaining in sector 15 with sector 26 removed is the Martin in-plane fit, which also yielded inconsistent sizes against the two stars in 2024.

There are eleven comparison dates linked by whole binary periods in this sector with at least 12 samples in the first block and nine in the second. I used each date's actual sampling times, translated to the original date. The three tilted fits to all visits rank third or fourth out of twelve after the cycle correction. Without that correction, they all rank first. This sensitivity to the baseline and sparse sampling limits the interpretation. A weak prediction matching weak data does little to identify a planet.

Run [cmfirst.py](cmfirst.py) with [the full-frame files](CMFULL.md), stellar models and [trajectory table](cmcrossing.csv). The [summary](cmfirst.csv) also includes raw and processed photometry with no cycle subtraction, and [individual comparisons](cmfirstparts.csv) include insertions of the predicted signals on each date. Only the 11 nonzero shifts count as comparisons. They can share data through the correction.

## Reverse the question

Next, add the sector 15 raw exposures to the other 16 visits and leave out sector 26. Keep the two stellar-plane options per geometry and starting points from [cmcrossing.py](cmcrossing.py). Compare the predicted gain in sector 26 before and after adding sector 15. Report all six, using the raw series with subtraction of nearby cycles as the primary comparison, and without it as a cross-check. This uses data we have seen. A good retrospective fit cannot replace a new prediction.

