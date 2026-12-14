"""Aperture extraction at TIC 1312638 when QLP is missing."""

import requests, zipfile, io
from pathlib import Path
from hipqlp import fits, np, check
from astropy.wcs import WCS

ra, dec = 73.181018, -34.437641
path = Path("sector31.zip")
if not path.exists():
    r = requests.get(
        "https://mast.stsci.edu/tesscut/api/v0.1/astrocut",
        params=dict(ra=ra, dec=dec, x=11, y=11, units="px", sector=31),
        timeout=240,
    )
    r.raise_for_status()
    assert r.content.startswith(b"PK")
    path.write_bytes(r.content)
with zipfile.ZipFile(path) as z:
    with fits.open(io.BytesIO(z.read(z.namelist()[0]))) as h:
        a = h[1].data
        ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t = a["TIME"][ok]
        cube = a["FLUX"][ok].astype(float)
        cx, cy = WCS(h[2].header).world_to_pixel_values(ra, dec)
        print("center, maximum", cx, cy, np.nanmax(np.nanmedian(cube[::25], axis=0)))
        print("corner", h[1].header.get("1CRV5P"), h[1].header.get("2CRV5P"))
y, x = np.indices(cube.shape[1:])
r = np.hypot(x - cx, y - cy)
bg = np.nanmedian(cube[:, r > 4.5], axis=1)
for radius in [1.5, 2, 2.5, 3]:
    flux = (cube[:, r < radius] - bg[:, None]).sum(1)
    use = np.isfinite(flux) & (flux > 0)
    if use.sum() < 100:
        print(radius, "unusable")
        continue
    z = check(
        t[use],
        1e6 * (flux[use] / np.median(flux[use]) - 1),
        9.035186451273868,
        3992.9726193839756,
        0.22,
    )
    print(radius, np.median(flux[use]), z.round(2))
