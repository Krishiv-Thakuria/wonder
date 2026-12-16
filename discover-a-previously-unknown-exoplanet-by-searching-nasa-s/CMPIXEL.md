# Where does the light disappear?

The [paired events](CMWINDOW.md) are centered close to the **CM Draconis binary** in the TESS images. The two most obvious neighboring stars are disfavored as the sole source. TESS cannot resolve the binary or rule out an even closer blend, a flare-related feature, spots or instrumental effects at the target.

![The seven TESS difference images and the location of the missing light](cmlocate.png)

## A reference in the same images

The two red dwarfs eclipse each other every 1.268 days with an intervening secondary eclipse. For each of the seven comparison visits with coverage I estimated their image by subtracting the median during deep primary eclipse from the median away from eclipse. I used this position as the origin. The prediction times were inherited from [the original experiment](CMDRA.md). The estimate includes all 14 later crossing windows, including one with a bright spike.

I fitted each calibrated pixel with a local line, two spacecraft pointing terms and an indicator for the predicted window. The difference images show the sum of both measured deficits per visit. For localization I measured the east and north first moments of the light loss in a radius of 2.65 pixels, rotated to sky coordinates with the image WCS. I added the 14 moments in relative-flux units and divided by the total relative loss. This avoids dividing individual noisy images by small numbers. The result falls **0.52 arcsec west and 1.33 arcsec north** of the binary, an offset of 1.43 arcsec. Each component of the pair considered alone gives offsets of 1.08 and 1.74 arcsec. Omitting a visit moves the combined result no farther than 2.05 arcsec from the origin.

The average drop ranges from 1,185 to 1,237 ppm in four circular apertures and is 1,197 ppm in the pipeline mask. The dip position without pointing terms is 2.02 arcsec from the origin, with much larger estimated scatter.

## How large an offset could hide?

From the [Gaia archive](https://gea.esac.esa.int/archive/), I propagated [DR4](cmfield4.csv) coordinates to each visit, including the binary's large proper motion. [DR3](cmfield3.csv) gives similar positions. The nearby white dwarf and a fainter source are about 27 and 19 arcsec away in 2024. A bounded aperture pulls the observed light loss toward the center. To estimate this bias I shifted the binary image to each neighbor with bilinear interpolation and repeated the moment calculation. The predicted offsets fall to about 22 and 16 arcsec.

I repeated each pair at integer binary periods away from the prediction. There were 98 usable control pairs. I resampled one pair per visit 32,768 times, centering the resulting noise in flux and both moments. I added a simulated loss equal to the observed mean at each of the three locations. The central model gives a 95th percentile offset of **4.31 arcsec**. The neighbors give 5th percentile offsets of 14.41 and 8.71 arcsec. Without pointing correction the central model's 95th percentile grows to 16.52 arcsec.

These are empirical scale checks. The controls are finite, the deepest flares affect their tails, and the model assumes the same image shape for stars of different colors. It assumes equal normalized losses across windows. It does not measure a false-positive probability or independently establish transit significance. In particular, a change in the binary's own brightness would have the same position.

[Per-visit measurements and controls](cmpixel.csv) · [Difference pixels](cmimages.csv) · [Resampling and omissions](cmlocate.csv) · [MAST files and hashes](cmpixel_files.csv)

## Reproduce

    python cmlocate.py

For a fresh reduction of the [NASA TESS data at MAST](https://archive.stsci.edu/missions-and-data/tess), also run the following. The pixel files total about 300 MB. The scripts use the shared Gaia snapshots when present.

    python cmgaia.py
    python cmpixel.py
    python cmlocate.py
