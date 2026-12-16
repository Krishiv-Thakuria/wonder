# Can glare hide the predicted eclipse near TOI-1438?

**The original method recovered a median 97.5% of the artificial flux loss in 20 red test images.** Even with a broader image of the star, recovery was 78.6%. These simulations make severe suppression by the measurement step less likely. They cannot rule out a much redder source of the missing light.

## Replaying the original measurement

The [bright neighbor model](SHADOW1438.md) would remove 27.3% of the neighbor's light at all 20 visits, assuming equal fractional losses in TESS, r and i. I used the [Pan-STARRS reference brightness](psmean1438.csv) in each corresponding band, with no cross-survey color term. There is only **one** Pan-STARRS r measurement. Treat these as proxy fluxes.

For each real image, I shifted the [ZTF science PSF](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_metadata.html) from its quadrant-center estimate to the neighbor's predicted position, normalized the sum and injected both positive and negative light into separate copies in memory. I reran the original robust local sky and source fit, checking that the unchanged images reproduce the published fluxes. The quantity below is the measured flux change divided by the known change, before any response correction.

| Inserted profile | Median recovery on test visits | Estimated natural eclipse relative to the proxy brightness |
|---|---:|---:|
| Published shape | 97.5% | 0.4% (−8.1 to 10.0%) |
| Width increased 15% | 78.6% | 0.5% (−10.0 to 12.3%) |
| Offset by 0.25 pixels on each axis | 93.0% | 0.3% (−8.7 to 10.5%) |
| Width reduced 10% | 113.1% | 0.4% (−7.0 to 8.8%) |

The final column fits a common amplitude to the paired control-minus-test differences, using the response measured from the two injection signs on both visits and fixed original inverse variance weights. Rescale by the response to the test losses alone. The 95% ranges resample 19 test dates with their controls 10,000 times. Even the broader source plus a linear sky yields an upper endpoint of 16.2%. The [earlier 2.2% measurement](SHADOW1438.md) used the measured controls as its denominator and combined the bands differently.

These are conditional tests. A synthetic PSF does not recreate detector saturation, unknown local PSF structure, calibration errors, adverse timing, a color mismatch or the original production of the images. No additional Poisson noise was added.

## Check with the reference-subtracted images

For [18 pairs with clear cores](ZMASK.md), I fit the public difference PSFs with three local sky models, masking extreme pixels and using the science zero point as an approximate relative scale. The number of pairs pointing to dimming changes from 12 with a constant or plane to 6 with a quadratic surface. With a plane, the rank correlation with the original paired flux changes is 0.97. This reuses the same exposures and offers no independent confirmation. The custom fit is separate from the [official forced photometry service](https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_zfps_userguide.pdf).

[Responses](zfake_pixels.csv) · [All combined results](zfake_summary.csv) · [PSF files and hashes](zpsf.csv) · [Paired sign checks](zsign.csv)

    python zfake.py --tables

For a full public pixel replay, run these in order and retry any missing archive transfers.

    python zpsf.py --science
    python zfake.py
    python zpair.py
    python zsign.py

Data from ZTF at NASA/IPAC IRSA and Pan-STARRS1 at MAST.
