"""Compact exact 39-window data for the two-star test."""

import gzip
import io

import numpy as np

p = 11.667448271236596
e = 1791.6237393827757


def save():
    from model6257 import binned, segments

    data = segments("spoc") + segments("qlp")
    t, y, sec, n, w, _, minutes = binned(data, 0)
    t2, v, _, _, w2, _, _ = binned(data, 1)
    np.testing.assert_equal(t2, t)
    a = np.column_stack([sec, n, t, minutes, y, v, w, w2])
    with (
        open("pairbins.csv.gz", "wb") as f,
        gzip.GzipFile(fileobj=f, mode="wb", mtime=0, filename="") as z,
        io.TextIOWrapper(z, encoding="ascii") as txt,
    ):
        np.savetxt(
            txt,
            a,
            fmt=["%d", "%d", "%.17g", "%d"] + ["%.17g"] * 4,
            delimiter=",",
            comments="",
            header="sector,cycle,hour,minutes,corr_ppm,raw_ppm,w_corr,w_raw",
        )


def data(col):
    sec, n, t, minutes, y, v, w, w2 = np.loadtxt(
        "pairbins.csv.gz", skiprows=1, delimiter=","
    ).T
    _, j = np.unique(n, return_inverse=True)
    assert len(t) == 4225 and len(set(n)) == 39
    counts = np.bincount(j)
    a = t - (np.bincount(j, weights=t) / counts)[j]
    ss = np.bincount(j, weights=a * a)

    def project(x):
        return (
            x
            - (np.bincount(j, weights=x) / counts)[j]
            - a * (np.bincount(j, weights=x * a) / ss)[j]
        )

    z = (y, v)[col]
    np.testing.assert_allclose(z, project(z), atol=1e-8)
    return t, z, sec, n, (w, w2)[col], project, minutes


if __name__ == "__main__":
    save()
    for c in (0, 1):
        data(c)
