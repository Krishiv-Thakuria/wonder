"""Identify the origin of an unusually deep fast-survey signal with independent pixel weights."""

import io
import hashlib
import requests
from astropy.io import fits
from astropy.wcs import WCS
from emberbridge import base, read, write, np

name = "tess2023289093419-s0071-0000000402365398-0266-s_tp.fits"
url = (
    "https://stpubdata.s3.amazonaws.com/tess/public/tid/s0071/0000/0004/0236/5398/"
    + name
)
# TIC catalog positions and motions from neighbors1438.tic
stars = [
    (402365398, 50.0170058158555, 19.792986881581, 18.9858, -25.1479),
    (402365399, 50.0205308022004, 19.7991400124706, 0.795458, -7.75079),
]


def run():
    r = requests.get(url, timeout=210)
    r.raise_for_status()
    sha = hashlib.sha256(r.content).hexdigest()
    print(sha, flush=True)
    with fits.open(io.BytesIO(r.content)) as h:
        assert h[0].header["TICID"] == 402365398
        d = h[1].data
        m = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
        t = d["TIME"][m].astype(float)
        y = d["FLUX"][m].astype(float)
        ap = (h[2].data & 2) != 0
        w = WCS(h[2].header)
    y = np.nan_to_num(y)
    yy, xx = np.indices(ap.shape)
    pos = []
    for tic, ra, dec, pm, pn in stars:
        x, v = w.world_to_pixel_values(
            ra + pm * 23.8 / 3.6e6 / np.cos(np.deg2rad(dec)), dec + pn * 23.8 / 3.6e6
        )
        pos.append([float(x), float(v)])
    print(pos, flush=True)
    p, e = 0.17893492525733606, 3247.3394108174757
    cycle = np.rint((t - e) / p).astype(int)
    dx = (t - e) / p - cycle
    records = []
    for j in np.unique(cycle):
        g = cycle == j
        a = y[g & (abs(dx) < 0.065)]
        b = y[g & (abs(dx) > 0.34) & (dx > 0)]
        c = y[g & (abs(dx) > 0.34) & (dx < 0)]
        if min(map(len, [a, b, c])) < 6:
            continue
        records.append(
            (
                int(j),
                0.5 * (np.median(b, axis=0) + np.median(c, axis=0))
                - np.median(a, axis=0),
            )
        )
    data = np.array([r[1] for r in records])
    primary = np.median(data, axis=0)
    out = []
    for i, j in np.ndindex(ap.shape):
        out.append(
            dict(
                sha=sha,
                i=i,
                j=j,
                aperture=int(ap[i, j]),
                ref=np.median(y[:, i, j]),
                diff=primary[i, j],
            )
        )
    write("emberwhichpix.csv", out)
    rows = []
    for sel in range(3):
        k = np.array([i % 2 == sel or sel == 2 for i, d in records])
        q = data[k]
        print(sel, len(q), "loss", np.median(q[:, ap].sum(1)))
        for rad in [1.8, 2.5, 3.3]:
            valid = np.hypot(xx - np.mean(pos, 0)[0], yy - np.mean(pos, 0)[1]) <= rad

            def center(x):
                return (x[:, valid] @ np.c_[xx[valid], yy[valid]]) / x[:, valid].sum(1)[
                    :, None
                ]

            xy = center(np.median(q, axis=0)[None, :])[0]
            rng = np.random.default_rng(370)
            samples = np.array(
                [
                    np.median(q[rng.integers(len(q), size=len(q))], axis=0)
                    for _ in range(300)
                ]
            )
            dist = np.linalg.norm(pos - xy, axis=1)
            scatter = center(samples).std(0)
            print(rad, np.round([*xy, *scatter, *dist], 3))
            rows.append(
                dict(
                    parity=sel,
                    radius=rad,
                    n=len(q),
                    x=xy[0],
                    y=xy[1],
                    sx=scatter[0],
                    sy=scatter[1],
                    wd=dist[0],
                    other=dist[1],
                    aperture_loss=np.median(q[:, ap].sum(1)),
                )
            )
    write("emberwhich.csv", rows)


if __name__ == "__main__":
    run()
