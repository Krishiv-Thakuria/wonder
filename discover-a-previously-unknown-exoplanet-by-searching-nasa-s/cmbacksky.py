"""Check historical images at the sky positions occupied by CM Dra during TESS."""

from pathlib import Path
from cmgaia import coords
from compact109 import read, write, base, np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.wcs import FITSFixedWarning
import requests, time, hashlib, warnings
from scipy.stats import median_abs_deviation as mad

warnings.filterwarnings("ignore", category=FITSFixedWarning)
origin = (248.5715, 57.17)
cdec = np.cos(np.deg2rad(origin[1]))
star = next(
    r for r in read(base / "cmfield4.csv") if r["source_id"] == "1431176943768690816"
)


def xy(a, b):
    return (np.asarray(a) - origin[0]) * 3600 * cdec, (np.asarray(b) - origin[1]) * 3600


def sky(year):
    return np.asarray(xy(*coords(star, year)))


def pixel(w, x, y):
    return w.all_world2pix(origin[0] + x / (3600 * cdec), origin[1] + y / 3600, 0)


def filenames():
    root = "https://ps1images.stsci.edu/cgi-bin/"
    query = "ra=248.5715&dec=57.1700"
    yield "ps1.txt", root + "ps1filenames.py?" + query + "&filters=izry&type=stack"
    yield (
        "ps1cat.txt",
        "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?"
        + query
        + "&radius=0.026&nDetections.gt=1&columns=[objID,raMean,decMean,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag]",
    )
    yield (
        "dss.fits",
        "https://archive.stsci.edu/cgi-bin/dss_search?v=poss2ukstu_red&r=248.5715&d=%2B57.1700&e=J2000&h=6.0&w=6.0&f=fits&c=none",
    )
    for k in "rizy":
        nm = f"/rings.v3.skycell/2439/039/rings.v3.skycell.2439.039.stk.{k}.unconv.fits"
        assert nm in Path("cmcheck_ps1.txt").read_text()
        yield (
            k + ".fits",
            root + "fitscut.cgi?" + query + "&size=520&format=fits&red=" + nm,
        )


def download():
    log = []
    for name, url in filenames():
        path = Path("cmcheck_" + name)
        if not path.exists():
            time.sleep(4)
            r = requests.get(url, timeout=120)
            r.raise_for_status()
            if name.endswith(".fits"):
                assert r.content.startswith(b"SIMPLE")
            path.write_bytes(r.content)
        log.append(
            dict(
                name=path.name,
                url=url,
                sha=hashlib.sha256(path.read_bytes()).hexdigest(),
            )
        )
    write("cmbackfiles.csv", log)


def image(k):
    d, h = fits.getdata("cmcheck_" + k + ".fits", header=True)
    return d.astype(float), WCS(h), h


def apertures(k, radius=1.5):
    d, w, h = image(k)
    assert h["FPA.ZP"] == 25.0 and d.shape == (520, 520)
    # Count the flux within a 1.5 arcsecond radius of every grid position.
    # Subtract a local annulus. Also retain the total without this correction.
    step = 0.25
    coord = np.arange(-11, 11.01, step)
    x, y = np.meshgrid(coord, coord)
    low, high = sky(2019.70), sky(2024.95)
    path = high - low
    f = np.clip(
        ((x - low[0]) * path[0] + (y - low[1]) * path[1]) / (path @ path), 0.0, 1.0
    )
    offset = np.hypot(x - low[0] - path[0] * f, y - low[1] - path[1] * f)
    mid = sky(2022.8)
    q = offset <= 4.0
    xx, yy = x[q], y[q]
    keep = np.hypot(xx - mid[0], yy - mid[1]) <= 4.0
    col, row = pixel(w, xx, yy)
    gy, gx = np.mgrid[-14:15, -14:15]
    ax = np.rint(col).astype(int)[:, None, None] + gx
    ay = np.rint(row).astype(int)[:, None, None] + gy
    r = np.hypot(ax - col[:, None, None], ay - row[:, None, None]) * 0.25
    pix = d[ay, ax]
    core = r <= radius
    ann = (r >= 2.0) & (r <= 3.2)
    mask = (core & ~np.isfinite(pix)).sum((1, 2))
    total = np.nansum(np.where(core, pix, 0.0), axis=(1, 2))
    level = np.nanmedian(np.where(ann, pix, np.nan), axis=(1, 2))
    excess = total - core.sum((1, 2)) * level

    def mag(f):
        return 25.0 - 2.5 * np.log10(max(f, 1.0) / h["EXPTIME"])

    # Toy injections use a circular Gaussian. The PSF varies across a stack.
    psf = np.exp(-0.5 * (r / (1.8 / 2.35482)) ** 2)
    psf /= psf.sum(axis=(1, 2))[:, None, None]
    # For a 0.1% loss by a fully disappearing object in the TESS band.
    required = 10.1645 + 7.5
    injected = h["EXPTIME"] * 10 ** (0.4 * (25.0 - required))
    shifted = pix + psf * injected
    signal = np.nansum(np.where(core, shifted, 0.0), axis=(1, 2)) - core.sum(
        (1, 2)
    ) * np.nanmedian(np.where(ann, shifted, np.nan), axis=(1, 2))
    # A local median can increase by at most the largest added annulus value.
    # Hence a sufficient injected flux for exceeding the actual local maximum
    # at every tested position follows from this lower bound on aperture gain.
    minimum = np.sum(core * psf, axis=(1, 2)) - core.sum((1, 2)) * np.max(
        psf * ann, axis=(1, 2)
    )
    assert np.min(minimum) > 0.45
    out = []
    for label, j in (("center", keep), ("track", np.ones(len(keep), bool))):
        i = np.argmax(np.where(j, excess, -np.inf))
        good = j & (mask == 0)
        out.append(
            dict(
                band=k,
                region=label,
                n=j.sum(),
                masked=(j & ~good).sum(),
                east=xx[i],
                north=yy[i],
                peak=excess[i],
                raw_peak=mag(np.max(total[j])),
                peak_mag=mag(excess[i]),
                sure=mag(np.max((excess[i] - excess[good]) / minimum[good])),
                min_gain=np.min(minimum[good]),
                min_recovered=np.min((signal[good] - excess[good]) / injected),
                dimmest=mag(np.min(signal[good])),
                fraction=np.mean(signal[good] > excess[i]),
            )
        )
    return out


def check():
    download()
    stars = read("cmcheck_ps1cat.txt")
    cx, cy = np.array([xy(float(r["raMean"]), float(r["decMean"])) for r in stars]).T
    out = []
    for year in [2019.73, 2022.8, 2024.53]:
        x, y = sky(year)
        dist = np.hypot(cx - x, cy - y)
        j = np.argmin(dist)
        out.append(
            dict(year=year, east=x, north=y, nearest=dist[j], obj=stars[j]["objID"])
        )
    write("cmbackcat.csv", out)
    d = []
    for k in "rizy":
        u = apertures(k)
        d += u
        for r in u:
            print(
                k,
                r["region"],
                r["n"],
                r["masked"],
                *[
                    round(r[a], 3)
                    for a in (
                        "raw_peak",
                        "peak_mag",
                        "min_recovered",
                        "dimmest",
                        "fraction",
                    )
                ],
            )
    write("cmbacksky.csv", d)


if __name__ == "__main__":
    check()
