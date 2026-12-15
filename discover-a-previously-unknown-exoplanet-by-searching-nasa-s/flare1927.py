"""Check whether the brightening near WD 1927+111 points back to a cool star."""

import hashlib
import json
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from astropy.wcs import WCS

from emberstars import fields

base = Path(__file__).resolve().parent
name = "tess2024196212429-s0081-0000000134846687-0276-s_tp.fits"


def get():
    catalog = "flare1927.json"
    if not Path(catalog).exists() and not (base / catalog).exists():
        q = {
            "service": "Mast.Catalogs.Filtered.Tic",
            "params": {
                "columns": ",".join(fields + ["pmRA", "pmDEC"]),
                "filters": [{"paramName": "ID", "values": ["134846687", "134846717"]}],
            },
            "format": "json",
            "pagesize": 20,
            "page": 1,
        }
        r = requests.post(
            "https://mast.stsci.edu/api/v0/invoke",
            data={"request": json.dumps(q)},
            timeout=120,
        )
        r.raise_for_status()
        a = r.json()["data"]
        assert len(a) == 2
        Path(catalog).write_text(
            json.dumps(
                [{k: r[k] for k in fields + ["pmRA", "pmDEC"]} for r in a], indent=2
            )
        )
    if not Path(name).exists():
        url = (
            "https://stpubdata.s3.amazonaws.com/tess/public/tid/s0081/0000/0001/3484/6687/"
            + name
        )
        r = requests.get(url, timeout=180)
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE")
        Path(name).write_bytes(r.content)
    print(hashlib.sha256(Path(name).read_bytes()).hexdigest())
    return json.loads(
        (Path(catalog) if Path(catalog).exists() else base / catalog).read_text()
    )


from scipy.optimize import least_squares

from measure import write


def image(t, y, when, window=3.5):
    d = (t - when) * 1440
    on = (d > -1.8) & (d < window)
    off = (d > -45) & (d < -6)
    if sum(on) < 2 or sum(off) < 13:
        return None
    return y[on].mean(0) - np.median(y[off], axis=0)


def center(z):
    y, x = np.mgrid[:11, :11]
    use = (x >= 3) & (x <= 8) & (y >= 4) & (y <= 9)
    b = z[use]

    # Elliptical Gaussian approximation to the central response.
    def residual(a):
        cx, cy, sx, sy, r, h, o = a
        u = (x[use] - cx) / sx
        v = (y[use] - cy) / sy
        return h * np.exp(-0.5 * (u * u + v * v + 2 * r * u * v)) + o - b

    fit = least_squares(
        residual,
        [5.6, 6.0, 0.82, 0.82, 0.0, max(1.0, b.max()), 0.0],
        bounds=(
            [4.2, 4.6, 0.45, 0.45, -0.62, 0.0, -np.inf],
            [7.0, 7.5, 1.55, 1.55, 0.62, np.inf, np.inf],
        ),
    )
    return fit.x[:2]


def rotation(t, y, x, z, prot=9.134):
    # Use the published rotation period for the M star. Fit co-varying light
    # after allowing a low-order drift and the measured pointing corrections.
    u = t - t.mean()
    a = 2 * np.pi * u / prot
    X = np.column_stack(
        [np.ones_like(t), u, u * u, x, z, x * x, x * z, z * z, np.sin(a), np.cos(a)]
    )
    signal = y[:, 5:8, 5:7].sum((1, 2))
    mask = np.ones(len(u), bool)
    for _ in range(5):
        coeff = np.linalg.lstsq(X[mask], signal[mask], rcond=None)[0]
        res = signal - X @ coeff
        mask = abs(res) < 4 * 1.4826 * np.median(abs(res))
    basis = np.linalg.lstsq(X[mask], y[mask].reshape(mask.sum(), -1), rcond=None)[0][
        -2:
    ]
    return (coeff[-2:] @ basis / np.linalg.norm(coeff[-2:])).reshape(11, 11)


def measure():
    rec = get()
    assert (
        hashlib.sha256(Path(name).read_bytes()).hexdigest()
        == "6140acf0847c027375b29c057406bf7ec9f89f02f80201091a9a58f14e287803"
    )
    with fits.open(name) as h:
        a = h[1].data
        ok = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t, y, x, z = [
            a[k][ok].astype(float) for k in ("TIME", "FLUX", "POS_CORR1", "POS_CORR2")
        ]
        assert np.isfinite(y).all()
        w = WCS(h[2].header)
    when = 3524.68315
    peak = abs(t - when) < 0.002
    ref = np.array([np.mean(x[peak]), np.mean(z[peak])])

    def coord(r):
        ra = r["ra"] + r["pmRA"] * 24.56 / 3.6e6 / np.cos(np.deg2rad(r["dec"]))
        dec = r["dec"] + r["pmDEC"] * 24.56 / 3.6e6
        return np.array(w.world_to_pixel_values(ra, dec)) + ref

    wd, md = [coord(r) for r in sorted(rec, key=lambda r: r["ID"])]
    axis = md - wd

    def position(p):
        return (p - wd) @ axis / (axis @ axis)

    flare = image(t, y, when)
    rot = rotation(t, y, x, z)
    c = center(flare)
    r = center(rot)
    print("positions", wd, md, c, r, "projection", position(c), position(r))
    print("radial separation", np.linalg.norm(w.pixel_scale_matrix @ axis) * 3600)
    print("rot peak", rot.max(), np.round(rot[4:9, 4:9], 1))
    # Estimate the random contribution by adding actual nearby noise patterns.
    times = np.random.default_rng(1927).choice(
        t[abs(t - when) > 0.2], 512, replace=False
    )
    e = []
    for m in times:
        test = image(t, y, m)
        if test is None:
            continue
        e.append(center(flare + test))
    print(
        "noise",
        len(e),
        np.percentile(e, [2.5, 50, 97.5], axis=0),
        np.percentile(position(np.array(e)), [2.5, 50, 97.5]),
    )
    print(
        "other intervals",
        [position(center(image(t, y, when, end))) for end in [1.6, 5.6, 7.6]],
    )
    out = []
    for tag, p in [("WD", wd), ("M", md), ("flash", c), ("rotation", r)] + [
        ("noise", j) for j in e
    ]:
        out.append({"tag": tag, "x": p[0], "y": p[1], "along": position(p)})
    write("flare1927_centers.csv", out)
    write(
        "flare1927_images.csv",
        [
            {"row": i, "col": j, "flash": flare[i, j], "rotation": rot[i, j]}
            for i, j in np.ndindex(flare.shape)
        ],
    )


if __name__ == "__main__":
    measure()
