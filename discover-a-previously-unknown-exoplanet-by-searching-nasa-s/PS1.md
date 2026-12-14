# Did a neighboring star eclipse years before the TESS observations?

The bright targets saturate many Pan-STARRS images. Instead, look at the faint star closest to each target in our earlier tables. A deep eclipse there could mimic a small planet. This test relies on extrapolating a linear clock back years before TESS, and even a good measurement can miss a real eclipse.

## What we learned

* **TOI-6257.** None of 164 listed individual exposures came within seven hours of a predicted center. No test of the close companion.
* **TOI-1438.** One usable i-band exposure of TIC 1718261084 fell 50 minutes before predicted center. The faint star was about 6 to 9 percent dimmer than in comparison images. It would need to lose about 79 percent of its light in the TESS band at full eclipse. Only 54 percent of the resampled orbits put this exposure inside the transit. The catalog flags the detection as on a diffraction spike. Even the preceding exposure outside the nominal event appeared 6 to 10 percent fainter. The near-edge timing and measurement scatter make this much weaker than the [Palomar test](TOI1438.md#independent-palomar-observations-of-the-nearest-alternative-source).
* **TOI-1630.** Two exposures of TIC 317593874 on the same night landed 19 and 30 minutes after predicted center. No loss is apparent. A 4.5 to 6 percent eclipse is disfavored if the timing, local background and relative calibration are accurate. There are only two nights for comparison and substantial differences between image and catalog photometry. This signal was already in a TESS pipeline table. Neither the host nor its planetary nature is established.

| Field | MJD in TAI | Fraction inside in timing draws | Controls / dates | Quadratic sky loss | Planar sky loss | Aperture loss |
|---|---:|---:|---:|---:|---:|---:|
| TOI-1438 | 55756.46879 | 0.538 | 32 / 12 | 9.25% | 5.56% | 5.83% |
| TOI-1630 | 55787.43827 | 0.960 | 3 / 2 | −4.36% | −1.62% | −1.40% |
| TOI-1630 | 55787.44565 | 0.923 | 3 / 2 | −1.69% | −0.55% | −2.15% |

Negative loss means brighter. For TOI-1438 the middle 80 percent of the quadratic estimates for the first row range from −3.8 to +18.1 percent as the control changes. Reusing the same exposure in every difference precludes treating these as independent trials. The last two rows also share controls.

## From the archive to the measurements

The [nine Gaia DR3 entries](gaia_ps1.csv) lack published DR3 epoch photometry. A 1.5 arcsec search at each position gives [536 PS1 DR2 detection records](ps1checks.csv). A catalog includes successful detections selectively. We therefore looked through the [inventory of individual exposures](warplist.csv) even where there was no catalog entry. Use the [PS1 timing conventions](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401391), the catalog midpoint or FITS start plus half the recorded exposure time, and Earth-center light travel correction. Compare against the actual TESS resampling draws in [physical1438.csv](physical1438.csv), [model6257.csv](model6257.csv) and [shape1630.csv](shape1630.csv). The fraction inside is conditional on that model. It does not allow for long-term changes in timing.

For the two fields with possible coverage, get every [MAST warp cutout](https://ps1images.stsci.edu/) in the relevant bands. Of [134 images](ps1stamps.csv), seven have nominal overlap. Three had no finite central pixels and one had too few reference stars. For each usable exposure estimate a common width and pointing offset with nearby stars, fit a circular Moffat profile with two sky models and also sum a five-pixel aperture. Use only the published faint-source position, adjusted for proper motion. Compare to same-band control frames with less than 5 percent overlap across the TESS timing draws, using at least three additional stars to normalize each pair.

The [field photometry](ps1stars.csv) and [pair measurements](ps1ratios.csv) allow an offline recalculation of the table. The catalog and cutout estimates use the same photons. For example the two TOI-1630 exposures are about 13 percent brighter in a simple comparison of catalog flux with other dates. Some catalog entries are [flagged](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812465/PS1%2BDetection%2BFlags) for a nearby spike. All these tests are exploratory. A disfavored blend is insufficient to claim a planet.

## Reproduce

Run the first command offline. To regenerate the measurements from MAST and ESA run the remaining commands in this directory with the README dependencies. Retry interrupted transfers. The inventory uses approximate dates to identify bands for retrieval. The measurements use header times.

    python ps1audit.py
    python ps1checks.py
    python warps.py --inventory --fetch
    python ps1fit.py
    python ps1audit.py
