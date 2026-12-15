"""Reduce narrowband residuals by receiver and half-hour visit.
Use named text members only after verifying the release.
"""

import csv
import gzip
import io
import re
import tarfile

import numpy as np

from pulsefetch import path, verify


def group(k, b):
    white = "white_residual" in b.splitlines()[2].decode()
    a = np.loadtxt(io.BytesIO(b), usecols=range(5 if white else 4))
    flags = np.loadtxt(io.BytesIO(b), usecols=(-1,), dtype=str)
    assert (a[:, -1] > 0).all()
    bins = []
    for flag in sorted(set(flags)):
        m = a[flags == flag]
        m = m[np.argsort(m[:, 0])]
        starts = [0]
        for i in range(len(m)):
            if m[i, 0] - m[starts[-1], 0] > 0.5 / 24:
                starts.append(i)
        for v in np.split(m, starts[1:]):
            weight = v[:, -1] ** -2
            avg = np.average(v[:, :-1], axis=0, weights=weight)
            bins.append(
                dict(
                    name=k,
                    receiver=flag,
                    n=len(v),
                    t=avg[0] - 56000,
                    mhz=avg[1],
                    delay=avg[2],
                    whitened=avg[-1],
                    err=weight.sum() ** -0.5,
                )
            )
    return sorted(bins, key=lambda v: v["t"])


def build():
    verify()
    rows = []
    with tarfile.open(path, "r|gz") as stream:
        for f in stream:
            if not f.isfile():
                continue
            m = re.fullmatch(
                r"[^/]+/residuals/([A-Z][0-9]+[+-][0-9]+[A-Z]?)_NG15yr_nb.full.res",
                f.name,
            )
            if not m:
                continue
            assert f.size < 50e6
            rows += group(m[1], stream.extractfile(f).read())
    assert len(set(r["name"] for r in rows)) == 68
    with (
        open("pulsechannel.csv.gz", "wb") as f,
        gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as stream,
        io.TextIOWrapper(stream, encoding="ascii", newline="") as text,
    ):
        w = csv.DictWriter(text, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows), sum(r["n"] for r in rows))


if __name__ == "__main__":
    build()
