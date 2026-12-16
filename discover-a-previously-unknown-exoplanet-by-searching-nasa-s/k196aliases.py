"""Test the missing crossings of shorter orbital periods at Kepler-196."""

from daypairs import np, mad, exposure, readcurve, meta, combine, alternate, box, write
from dawnload import source
from itertools import product
import sys


def samples():
    r, m, files = meta("6587002")
    p, e, d = [float(r[k]) for k in ("p", "e", "width")]
    out = []
    for f in files:
        t, y = readcurve(f)
        y = (y / np.median(y, axis=0) - 1) * 1e6
        noise = mad(np.diff(y, axis=0), scale="normal", axis=0) / np.sqrt(2)
        ok = alternate(t, m, 1.1)
        for divisor in range(1, 7):
            for i in range(
                int(np.ceil((t[0] - e) * divisor / p)),
                1 + int(np.floor((t[-1] - e) * divisor / p)),
            ):
                if divisor > 1 and i % divisor == 0:
                    continue
                c = e + i * p / divisor
                keep = ok & (abs(t - c) < max(3.4 * d, 0.45))
                if keep.sum() < 10:
                    continue
                x = t[keep] - c
                v = y[keep]
                for factor in [0.65, 1, 1.3]:
                    width = d * factor
                    z = box(x, p / divisor, width)
                    if (
                        z.sum() * exposure / width < 0.55
                        or min((x < -0.75 * width).sum(), (x > 0.75 * width).sum()) < 3
                    ):
                        continue
                    for order in [1, 2]:
                        A = np.column_stack(
                            [np.vander(x / d, order + 1, increasing=True), -z]
                        )
                        w = np.ones(len(x))
                        for _ in range(5):
                            W = A.T * w
                            G = np.linalg.inv(W @ A)
                            beta = G @ W @ v
                            w = np.minimum(
                                1.0,
                                2.5
                                / np.maximum(0.01, abs((v - A @ beta) / noise).max(1)),
                            )
                        dep = beta[-1]
                        err = np.sqrt(G[-1, -1]) * noise
                        out.append(
                            dict(
                                divisor=divisor,
                                i=i,
                                q=f["q"],
                                mid=c,
                                factor=factor,
                                order=order,
                                cover=z.sum() * exposure / width,
                                pdc=dep[0],
                                sap=dep[1],
                                err_pdc=err[0],
                                err_sap=err[1],
                            )
                        )
    write("k196extra.csv", out)
    return out


def run():
    if "--full" in sys.argv:
        rows = samples()
    else:
        rows = [{k: float(v) for k, v in r.items()} for r in source("k196extra.csv")]
    out = []
    for div, f, o in product(range(1, 7), [0.65, 1, 1.3], [1, 2]):
        sel = [
            r
            for r in rows
            if r["divisor"] == div and r["factor"] == f and r["order"] == o
        ]
        m = combine(sel)
        for k in ("pdc", "sap"):
            a = np.array([r[k] for r in sel])
            w = np.array([r["err_" + k] ** -2 for r in sel])
            m[k + "_sem"] = (
                np.sqrt(len(a) / (len(a) - 1) * np.sum((w * (a - m[k + "_mean"])) ** 2))
                / w.sum()
            )
        out.append(dict(divisor=div, factor=f, order=o, **m))
        if f == 1 and o == 1:
            print(
                div,
                len(sel),
                m["faint"],
                *(
                    round(m[k + "_" + prop], 2)
                    for k in ("pdc", "sap")
                    for prop in ("mean", "sem")
                ),
            )
    write("k196alias.csv", out)
    for div in range(1, 7):
        v = [r[k + "_mean"] for r in out if r["divisor"] == div for k in ("pdc", "sap")]
        print(div, round(min(v), 1), round(max(v), 1))


if __name__ == "__main__":
    run()
