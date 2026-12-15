"""Fit Kepler pixel response functions to fixed transit clocks and comparison planets."""

import numpy as np
from astropy.io import fits
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares

from kestfetch import Path, base, leads, photos, read
from kestfetch import write as write


def local(f):
    return f if Path(f).exists() else base / f


def positions(v):
    k = v["kic"]
    hdr = fits.getheader(photos(k)[0], 0)
    ra, dec = hdr["RA_OBJ"], hdr["DEC_OBJ"]
    c = np.cos(np.deg2rad(dec))
    nearby = []
    for z in read(local("kestgaia.csv")):
        dx = (float(z["ra"]) - ra) * 3600 * c
        dy = (float(z["dec"]) - dec) * 3600
        if np.hypot(dx, dy) > 27:
            continue
        nearby.append((np.hypot(dx, dy), z, dx, dy))
    nearby.sort(key=lambda x: x[0])
    assert nearby[0][0] < 1.5
    stars = []
    for sep, z, dx, dy in nearby:
        r = dict(
            kic=k,
            source=z["source_id"],
            g=z["phot_g_mean_mag"],
            pmra=float(z["pmra"] or 0),
            pmdec=float(z["pmdec"] or 0),
        )
        east = dx - (5 / 1000) * r["pmra"]
        north = dy - (5 / 1000) * r["pmdec"]
        if not stars:
            ref = np.array([east, north])
        x, y = np.array([east, north]) - ref
        stars.append(dict(**r, east=x, north=y, sep=np.hypot(x, y)))
    return stars


def load(path):
    with fits.open(path, memmap=False) as h:
        hdr = h[0].header
        q = hdr["QUARTER"]
        channel = "%02d.%d" % (hdr["MODULE"], hdr["OUTPUT"])
        d = h[1].data
        t = d["TIME"].astype(float)
        pos = np.column_stack((d["POS_CORR1"], d["POS_CORR2"])).astype(float)
        ok = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(pos).all(1)
        if ok.sum() < 100:
            return
        mask = ((h[2].data & 1) > 0) & (np.isfinite(d["FLUX"][ok]).mean(0) > 0.97)
        y = d["FLUX"][:, mask].astype(float)
        ok &= np.isfinite(y).all(1)
        t, y, pos = t[ok], y[ok], pos[ok]
        if len(t) < 100:
            return
        ph = h[2].header
        xy = np.array(np.nonzero(mask))[::-1].astype(float)
        uv = np.array([ph["CRPIX1"] - 1, ph["CRPIX2"] - 1])
        detector = np.array([ph["CRVAL1P"], ph["CRVAL2P"]]) + uv
        J = np.diag([ph["CDELT1"] * 3600, ph["CDELT2"] * 3600]) @ np.array(
            [[ph["PC1_1"], ph["PC1_2"]], [ph["PC2_1"], ph["PC2_2"]]]
        )
        ap = (h[2].data[mask] & 2) > 0
        return q, channel, xy, uv, detector, J, t, y, pos, ap


def response(channel, xy, detector, J, uv, y):
    maps = []
    distances = []
    with fits.open("kplr" + channel + "_2011265_prf.fits", memmap=False) as h:
        for z in h[1:]:
            ref = [z.header["CRVAL1P"], z.header["CRVAL2P"]]
            distances.append(np.linalg.norm(ref - detector))
            maps.append(np.nan_to_num(z.data.astype(float)))
            assert z.header["CDELT1P"] == z.header["CDELT2P"] == 0.02
    field = np.average(maps, axis=0, weights=1 / np.maximum(np.asarray(distances), 1))
    field /= field.sum() * 0.02**2
    center = (np.array(field.shape) - 1) * 0.5

    def model(uv):
        coord = (xy[:, None, :] - np.asarray(uv).reshape(-1, 2).T[:, :, None]) / 0.02
        return map_coordinates(
            field,
            center[:, None, None] + coord[::-1],
            order=1,
            mode="constant",
            cval=0.0,
        )

    # Absorb a constant astrometric zero-point difference and the local sky level
    # by fitting the median image. Test locations are offsets relative to this center.
    med = np.median(y, axis=0)
    scale = np.sum(med)
    assert scale > 0

    def residual(x):
        return x[2] * model(x[:2])[0] + x[3] - med / scale

    fit = least_squares(
        residual,
        [*uv, 1, 0],
        bounds=([*(uv - 0.9), 0.1, -0.05], [*(uv + 0.9), 2, 0.05]),
    )
    assert fit.success
    ref = fit.x[:2]
    f0 = scale * fit.x[2]

    def source(delta):
        return model(ref + np.asarray(delta).reshape(-1, 2) @ np.linalg.inv(J).T)

    return source, f0, ref - uv, np.linalg.norm(fit.fun) / np.linalg.norm(med / scale)


def direct(f):
    q, ch, xy, uv, det, J, t, y, pos, ap = load(f)
    func, f0, dxy, err = response(ch, xy, det, J, uv, y)
    print(
        q,
        ch,
        len(t),
        y.shape[1],
        np.round(dxy, 3),
        round(err, 3),
        round(func([0, 0]).sum(), 3),
        round(f0),
        flush=True,
    )


if __name__ == "__main__":
    for v in leads:
        if photos(v["kic"]):
            print(
                v["name"],
                [
                    (a["source"], round(float(a["sep"]), 2))
                    for a in positions(v)
                    if a["sep"] < 12
                ],
            )
            for f in photos(v["kic"])[:5]:
                ch = "%02d.%d" % (fits.getval(f, "MODULE"), fits.getval(f, "OUTPUT"))
                if Path("kplr" + ch + "_2011265_prf.fits").exists():
                    direct(f)
