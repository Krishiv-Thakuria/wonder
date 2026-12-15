# A 2011 photograph tests the alternating-eclipse explanation

![Two May 2011 exposures of the neighbor and a comparison from September](pairps1.png)

**No deep eclipse is visible on the faint neighbor that night.** The circled source is TIC 1884561003, 5.78 arcseconds from TOI-6257. The [corrected-flux binary fit](PAIR6257.md) would put it in a long eclipse on May 18, 2011. The two Pan-STARRS y-band photographs come 9 minutes 27 seconds apart. They represent a single epoch. The brighter star is saturated. Blue-gray pixels have no usable value. The cutouts use the same inverse-hyperbolic-sine display scale.

| UTC on May 18 | Expected loss from corrected fit | Raw fit | Catalog loss | Curved background | Aperture |
|---|---:|---:|---:|---:|---:|
| 11:36:29 | 18.7% | 0% | −1.4% | −7.2% | −11.3% |
| 11:45:56 | 18.1% | 0% | −1.5% | −9.3% | −9.8% |

Negative losses mean the star appeared brighter. The predictions are the fractional loss **of the faint source alone** in the TESS band. Pan-STARRS uses a different band. These measurements test whether the nominal eclipse is plausible at this time. They cannot rule out the binary family or show a transit on the bright star.

## How reliable is the timing?

The [previous catalog test](PS1.md) found no measurements during a transit predicted from the bright-star fit. These two arrived about eight hours later. Extrapolating the doubled-period hypothesis to cycle −265 puts them only 1.03 and 1.19 hours after the long eclipse center in corrected data, but more than eleven hours after a short eclipse in raw data.

I repeated the timing calculation with 4,096 sector resamples. I retained either the best geometry in each reduction or all four [nominal full-data geometries](pairglobal.csv), including both cycle assignments. For each sample and geometry I optimized midpoint and accumulated drift on a three-minute grid within ±1.8 hours per parameter. This keeps the shapes fixed and varies timing and choice of shape. The grid approximates each event's score with linear interpolation at 1.5-minute spacing.

In the [four-shape comparison](pairtiming.csv), 45% and 43% of corrected resamples predict at least 15% loss. The corresponding raw fractions are 21% and 20%. The predictions depend strongly on the extrapolated period. These are sensitivity checks with previously selected geometries. They are not probabilities of a binary.

## How reliable are the images?

* I retrieved [all 28 listed y-band cutouts](pairps1meta.csv) at this location from the [Pan-STARRS archive](https://ps1images.stsci.edu/). Eight exposures on five dates gave usable forced photometry. I used [Gaia positions](gaia_ps1.csv), proper motions and reference stars to fit the image width and pointing. A Moffat profile estimates the neighbor's flux on a local background. I also summed the residual source in an aperture. See the [earlier extraction](ps1fit.py).
* I normalized each exposure against each different-night control with at least three common comparison stars, then took medians within and across control nights. I excluded May 18 as a reference. The two May measurements each have six comparisons on four other nights. The [individual comparisons](pairps1ratios.csv) include the reverse direction and the [summary](pairps1.csv) excludes these May references. A simple plane fits the primary's bright halo poorly. It gives apparent brightenings of 31–34%, and changes by tens of percent on control nights. Even with a curved fit, other nights vary by roughly 10%. Treat the values as approximate.
* The [catalog](ps1checks.csv) comparison uses the median of five other y-band detections of this source, with a different set of control images. Its two measurements use the same photons as the cutout estimates. The plotted catalog points are those with matching cutouts.

## Reproduce

For an offline check of the timing and photometry, run

    python pairtiming.py && python pairps1.py

For new cutouts and the figure, run in the challenge source directory

    python pairps1.py --fetch --measure
    python pairpsplot.py

The [image list](warplist.csv) and the per-file hashes are included. Credit to the [Pan-STARRS surveys and MAST](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812394/PS1%2BDatabase%2Bobject%2Band%2Bdetection%2Btables), ESA Gaia and the TESS mission.
