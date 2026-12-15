# How deep an eclipse would the neighbor actually need?

**The original catalog magnitudes probably understated how much red light is available.** Both faint neighbors are red. I estimated their flux in TESS from Pan-STARRS and separately tried the Gaia red photometer contrast. These results weaken arguments against contamination based solely on the size of the catalog eclipse requirement.

| Proposed signal | Catalog estimate | Optical interpolation | Gaia red contrast as a proxy |
|---|---:|---:|---:|
| TOI-1438, 107 ppm | 78.8% | 28.2–33.0% | 38.1% |
| TOI-6257, 215 ppm | 20.5% | 6.7–8.5% | 8.9% |

If the neighbor's baseline flux is q times that of the bright star, an observed fractional dip d requires the neighbor to lose d(1+q)/q. This assumes the same fraction of each star's light enters the aperture, no third star and a common timing pattern. These ranges show different assumptions, not confidence intervals. No model eliminates either neighbor.

## Evidence

* [Pan-STARRS DR2](https://catalogs.mast.stsci.edu/panstarrs/) mean positions match both Gaia neighbors within 0.11 arcsec. The [TOI-1438 neighbor](psmean1438.csv) has mean i, z and y magnitudes of 19.45, 19.13 and 18.68. The [TOI-6257 neighbor](psmean6257.csv) has i and y of 17.69 and 16.66, based on just three and seven measurements. Nearby bright stars may bias these measurements upward. I retain the bright stars' existing TESS magnitudes.
* I used the [SVO Filter Profile Service](https://svo2.cab.inta-csic.es/theory/fps/) to obtain optical responses. Fit a piecewise linear function in log wavelength and log flux density, with knots at the available filter pivots. Set the knot heights so that averaging through each Pan-STARRS band reproduces the published AB flux density. Either hold the spectrum constant outside the knots or extend its last slope. This simplified spectrum misses molecular absorption. For TOI-1438, using only i and y changes the required loss from 32.9% to 31.7% under the slope model.
* The first TESS conversion uses the SVO energy response and 2631.88 Jy zero point. As a sensitivity check I use a photon-weighted approximation with the [MIT TESS calibration convention](https://tess.mit.edu/public/tesstransients/pages/readme.html) of 2416 Jy. The two approaches yield broadly similar answers.
* [Gaia DR4 red photometry](dr4colors.csv) gives neighbor contrasts of 8.88 and 6.54 magnitudes, respectively. RP overlaps the TESS band without matching it exactly. Faint-star [individual RP readings](GAIA4.md) can be severely contaminated. Both surveys may share contamination from the same primary.

The [Gaia visits](GAIA4.md) and [Pan-STARRS images](PAIRPS1.md) still test the specific older predictions. The new light ratios change which eclipse shapes and times could fit TESS, so the new limits need a fresh model. Direct position measurements of the TESS signal and checks on its significance remain essential.

[Filter curves](bandcurves.csv) · [Every estimate](dr4dilution.csv)

    python dr4band.py

The optional archive rebuild uses dr4psmean.py, dr4colors.py, then dr4band.py --fetch before the calculation. Data from ESA/Gaia/DPAC, Pan-STARRS1 at MAST and the SVO Filter Profile Service.
