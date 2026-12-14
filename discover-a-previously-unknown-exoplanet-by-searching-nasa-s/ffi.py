import io, zipfile
from astropy.io import fits
import numpy as np
from pathlib import Path
import requests

if not Path("s97.zip").exists():
    url = "https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra=35.9882136&dec=-34.109436&x=11&y=11&units=px&sector=97"
    r = requests.get(url, timeout=180)
    r.raise_for_status()
    Path("s97.zip").write_bytes(r.content)
z = zipfile.ZipFile("s97.zip")
h = fits.open(io.BytesIO(z.read(z.namelist()[0])))
a = h[1].data
good = np.isfinite(a["TIME"]) & (a["QUALITY"] == 0)
t = a["TIME"][good]
cube = a["FLUX"][good].astype(float)
if __name__ == "__main__":
    print(np.round(np.nanmedian(cube[::40], axis=0)).astype(int))
    print([(t[i], t[i + 1]) for i in np.where(np.diff(t) > 0.4)[0]])
    print(
        [
            (n, 4187.919 + n * 9.99494, np.sum(abs(t - 4187.919 - n * 9.99494) < 0.085))
            for n in range(-25, -19)
        ]
    )
