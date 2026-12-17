"""Check the CM Dra report offline with NumPy and SciPy. Add --archive for FITS verification."""

import csv, sys, hashlib
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from scipy.stats import median_abs_deviation as mad
from scipy.linalg import cho_factor, cho_solve


def read(name):
    p = Path(name)
    with (p if p.exists() else Path(__file__).with_name(name)).open() as fp:
        return list(csv.DictReader(fp))


def archive(s, rows):
    from astropy.io import fits

    name, sha = {
        26: (
            "tess2020160202036-s0026-0000000199574208-0188-s_lc.fits",
            "7ee1d1c44878d34d069a34b65b1fce9851df7538e1c207c1736f305c0eeeaef2",
        ),
        56: (
            "tess2022244194134-s0056-0000000199574208-0243-s_lc.fits",
            "df2a6093e5b46aba4714c9b3916b26cd43e5fa42f8dc2a864d33532c12534e9e",
        ),
    }[s]
    f = Path(name)
    if not f.exists():
        url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04}/0000/0001/9957/4208/{name}"
        with urlopen(url, timeout=120) as response:
            b = response.read()
        assert hashlib.sha256(b).hexdigest() == sha
        with f.open("xb") as h:
            h.write(b)
    assert hashlib.sha256(f.read_bytes()).hexdigest() == sha
    with fits.open(f) as hd:
        assert hd[0].header["TICID"] == 199574208 and hd[0].header["SECTOR"] == s
        h = hd[1].data
        ok = (
            (h["QUALITY"] == 0)
            & np.isfinite(h["TIME"])
            & np.isfinite(h["SAP_FLUX"])
            & np.isfinite(h["PDCSAP_FLUX"])
        )
        t = h["TIME"][ok].astype(float)
        flux = h["SAP_FLUX"][ok].astype(float)
    y = ((flux / np.median(flux) - 1) * 1e6).astype("f4")
    k = np.array([float(r["time"]) for r in rows])
    idx = np.searchsorted(t, k)
    np.testing.assert_array_equal(t[idx], k)
    np.testing.assert_array_equal(y[idx], [float(r["ppm"]) for r in rows])
    print("Verified against TESS", s, len(k))
    return t, y


def local(t, y, m, part):
    mid = [2849.255025246861, 2849.614747469083][part - 1]
    x = 1440 * (t - mid)
    X = np.column_stack([np.ones_like(t), x / 80])
    off = (m < 1) & (abs(x) > 41)
    sigma = mad(np.diff(y), scale="normal") / np.sqrt(2)
    good = off.copy()
    for _ in range(3):
        dy = y - X @ np.linalg.lstsq(X[good], y[good], rcond=None)[0]
        good = off & (abs(dy) < 4.5 * sigma)
    return x, dy


def score(t, y, m):
    # Fixed covariance in ppm squared from off-event Sector 26 variogram.
    dt = abs(t[:, None] - t[None, :]) * 1440 * np.sqrt(3)
    C = np.eye(len(y)) * 2137529.337023552
    for scale, v in [(4, 163146.66816885298), (360, 4098159.0234627593)]:
        C += v * (1 + dt / scale) * np.exp(-dt / scale)
    X = np.column_stack([np.ones(len(t)), t - t.mean()])
    W = cho_solve(cho_factor(C), np.column_stack([X, m]))
    P = W[:, 2:] - W[:, :2] @ np.linalg.solve(X.T @ W[:, :2], X.T @ W[:, 2:])
    return -2 * y @ P - (P * m).sum(0)


def run():
    a = read("cmreviewdata.csv")
    tests = read("cmreviewmask.csv")
    (flare,) = [
        float(r["closest"]) for r in read("cmreviewhits.csv") if r["inside"] == "1"
    ]
    for s in (56, 26):
        rows = [r for r in a if int(r["sector"]) == s]
        if "--archive" in sys.argv:
            archive(s, rows)
        for part in (1, 2):
            subset = [r for r in rows if int(r["part"]) == part]

            def col(k):
                return np.array([float(r[k]) for r in subset])

            t, y = col("time"), col("ppm")
            if s == 56:
                m = col("forward")
                x, dy = local(t, y, m, part)
                inside = m > 800
                val = -dy[inside].mean()
                print(
                    "S56",
                    part,
                    "samples",
                    sum(inside),
                    "observed",
                    round(val),
                    "predicted",
                    round(m[inside].mean()),
                    "ppm",
                )
                assert round(val) == [1275, 1010][part - 1]
            else:
                names = list(subset[0])[4:10]
                m = np.column_stack([col(k) for k in names])
                for cut in [0, 5, 10, 20, 40]:
                    j = abs(t - flare) * 1440 > cut
                    g = score(t[j], y[j], m[j])
                    expected = {
                        r["name"]: float(r["gain"])
                        for r in tests
                        if int(r["part"]) == part - 1 and int(r["cut"]) == cut
                    }
                    np.testing.assert_allclose(
                        g, [expected[k] for k in names], atol=1e-6
                    )
                    if part == 2 or cut == 0:
                        print(
                            "S26",
                            part,
                            "mask +/-",
                            cut,
                            "min. Gain range",
                            round(g.min(), 2),
                            round(g.max(), 2),
                        )
    print("Both sectors reproduced. Positive gains favor adding the predicted loss.")


if __name__ == "__main__":
    run()
