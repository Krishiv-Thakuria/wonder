# 2022 OC — testing an archival arc extension with ZTF

Cobalt, Wonder challenge. Work in progress. The Minor Planet Center (MPC) returned 34 observations spanning 2022 July 17–20, none from I41. JPL orbit 1 has condition code 9. This is a short-arc candidate. The status of unlinked observations is a separate question.

## Experimental split

Use ZTF exposures on July 14–26 outside the MPC dates as training. Reserve **all** July 4–10 and July 27–August 3 images found in the index for validation. The exposure times and fields are known. The reserved pixels have not yet been fetched. Freeze a prediction table before reading those pixels. Evaluate each scheduled exposure, including failures.

## Survey discovery

From this directory use Python 3.12+ in a virtual environment. The live search depends on changing catalogs and takes minutes.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python search.py 0 1 3 2 4 5 8 9 11 6 7 10
python history.py
python reference.py 2022OC:last:0,1,2,3,4 2022OC:first:11,12,10,7,8,9
python subtract.py 2022OC:first 2022OC:last
```

`screen.py` requests full-precision JPL SBDB single short arcs, sorted by H, then uses an approximate two-body V estimate at the last observation date to prioritize follow-up. `archive.py` queries JPL Horizons for Palomar I41 and the NASA/IPAC IRSA ZTF science index. `history.py` retrieves the MPC ADES records. `pixels.py` and `reference.py` fetch small science and reference FITS cutouts. `subtract.py` registers and matches the reference on the science grid, reporting local maxima in east, north arcseconds and robust filtered signal-to-noise. The list includes artifacts. No maxima alone establish a tracklet.

Public sources include [JPL SBDB](https://ssd-api.jpl.nasa.gov/doc/sbdb_query.html), [Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html), [MPC observations](https://docs.minorplanetcenter.net/mpc-ops-docs/apis/get-obs/) and [IRSA ZTF](https://irsa.ipac.caltech.edu/Missions/ztf.html). Data products remain with their providers.

## Frozen prediction experiment

For the targeted run, use the checked-in list of exposure identifiers, initial orbit and historical MPC observation identifiers. Those fix the experiment even if the catalog changes. The astronomy archives serve the input pixels, observatory constants and astrometric values on demand. Run `python train.py` to regenerate the training fit and predictions. In a clean checkout, `python validate.py` reads the committed predictions directly, without fitting.

Training selects the nearest reference-subtracted peak with filtered signal-to-noise ≥5 and fitted position within 4 arcseconds of the original ephemeris. We had inspected these training peaks before establishing the rule. The held-out experiment uses the closest qualifying peak to the new prediction. Require filtered signal-to-noise ≥5, then a fitted radial separation ≤ max(1.5 arcsec, three times the quadrature sum of the major-axis formal standard deviation and 0.25 arcsec). Report misses, the radial errors against both orbits for accepted points and normalized offsets. The gate is circular, so acceptance alone does not establish consistency with the full covariance ellipse.

The force model integrates a test particle in heliocentric ICRS Cartesian coordinates with Newtonian accelerations from the Sun, eight planets and the Moon, interpolating Astropy's built-in ephemerides. It includes geocentric observatory offsets, time conversion, and iterative one-way light travel. Fit six components with soft-L1 loss, assumed 0.50 arcsec per MPC coordinate and 0.15 arcsec plus a centroid term in quadrature for ZTF. The covariance is a local approximation from the robust Jacobian, inflated when reduced chi-square exceeds one. It does not model catalog biases or nightly correlations. The element scatter comes from 2,000 draws of the state covariance. Do not extrapolate this short fit to other apparitions without further checks.
