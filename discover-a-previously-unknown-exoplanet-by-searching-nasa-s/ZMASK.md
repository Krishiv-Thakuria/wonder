# What does ZTF difference imaging leave visible?

![First red test exposure in each field](zmask.png)

The point of interest is the nearby faint star in each image, with the bright host in the large dark patch. A difference image shows changes from a reference observation. A missing value cannot tell us how bright the star was.

I retrieved public [IRSA ZTF](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_metadata.html) scimrefdiffimg.fits.fz cutouts for the existing matched ground tests and controls. I propagated approximate Gaia proper motions, converted coordinates with each image WCS and flagged nonfinite values and pixels more than 40 robust standard deviations below the median. Most flagged values occur in nearly flat patches near the lowest pixel value of that exposure. This is a conservative empirical mask, independent of the sign of any *small* signal. Clear means only that the central two-pixel radius passes this screen.

* **TOI-6257** — all central pixels fail on all 15 test images and 15 controls. These subtracted cutouts give no usable depth constraint on the neighbor. This does not invalidate the [earlier science image measurements](halo6257.csv) which have their own sky and glare problems.
* **TOI-1438** — 94 of 98 images pass, including 38 of the 40 [central red exposures](SHADOW1438.md). Red pairs 7 and 9 each have one image with one flagged pixel inside that radius. The remaining 18 pairs can still have large coherent artifacts, visible above the mask in the example. These are another reduction of the same photons.

[Exposure IDs](zpair.csv) · [Coordinates, mask fractions and SHA-256 checksums](zpair_status.csv)

    python zpair.py
    python zmaskplot.py

Rerun zpair.py to retry any failed transfers. The plot uses the first r-band test in each list. The pixels are in detector coordinates, centered on the neighbor. Based on observations obtained with the Samuel Oschin Telescope at Palomar Observatory as part of ZTF and made available by NASA/IPAC IRSA.
