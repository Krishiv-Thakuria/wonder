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
