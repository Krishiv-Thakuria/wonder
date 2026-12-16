# Does the timing track the motion of both stars?

The pair of dips shifts by hours between visits. A model using the sky positions of both stars follows most of the shift. Some discrepancies remain much larger than the nominal timing errors. This is a **descriptive fit after selection**, using the comparison dates as well as the search dates. Its errors cannot be converted to detection significance.

![Measured times and fits to 13 pairs](cmclockplot.png)

## Measuring each dip separately

I used every [aperture window](CMWINDOW.md) with two-minute samples and a predicted full width under 95 minutes. Thirteen pairs qualify. This excludes the long, complex crossings in sectors 24–26 and the 30-minute sampling in sector 15. For each dip I let the time move up to 39 minutes, allowed the duration to vary from 18 to 100 minutes and fitted the local line and depth again. The template uses a limb-darkened disk, integration across each exposure, and a robust loss. The assumed silhouette and impact parameter set the template shape only.

[All fits](cmtimes.csv) are reported. The raw-flux median duration is 46.6 minutes and the median fitted central depth is 1,880 ppm. Fitting for time and duration can increase the depths relative to a fixed-window mean. The first event in sector 16 hits the time bound and has a large brightening in its neighborhood. A flare also compromises sector 76. The fitting code reports local curvature errors that ignore stellar variability and additional minima. The raw and corrected centers differ by a median of 0.12 minutes but by up to 5.87 minutes. These are reductions of the same exposures.

## Reconstructing a transit across moving stars

I used the [binary orbit](https://arxiv.org/abs/2507.17035), including eccentricity 0.0038 and argument of periapse 119 degrees. In the sky plane each stellar center has a different position at its measured dip time. Dividing their displacement by the elapsed time gives the speed a third silhouette would need to cross both centers along the binary axis. Under the forward assignment the median inferred speed is 99.3% of the circular prediction of 53.5 km/s. This estimate includes a small correction for the curvature of a circular path. The assignments are model-dependent. The stars are unresolved.

I fitted a single period and epoch to both sets of times by solving for intersections of a circular path with the moving stars. I also allowed two ordinary linear clocks, one per dip, with separate periods and epochs. The clocks have four free parameters. The binary model uses the known stellar orbit. [Results](cmgeometry.csv) for raw photometry are shown here. [All pairs](cmpairs.csv) also include the local durations expected for central transits.

| Model | Median absolute timing residual | RMS residual |
|---|---:|---:|
| Two regular clocks | 55.5 min | 76.4 min |
| Moving stars, reverse | 7.4 min | 9.6 min |
| Moving stars, forward | 4.7 min | 7.7 min |

The forward fit gives about 27.93334 days. Both directions give similar speeds. A true direction measurement needs better treatment of the longer crossings and the changing gravitational field. The original observations were selected around moving-star predictions. The measured times therefore already favor that family. A clock outside these windows would not be found in this exercise. The original [reserved-data test](CMTEST.md) remains the separate prediction test.

## Reproduce from the shared tables

    python cmtimes.py
    python cmgeometry.py
    python cmclockplot.py
