"""Revisit the three full-span forecasts at Kepler-221 with independent local baselines."""

from turnsearch import (
    np,
    masks,
    keep,
    fields,
    source,
    write,
    readcurve,
    sys,
)
from scipy.stats import median_abs_deviation as mad
from pathlib import Path
from suncheck import box


def measure(k, mode, forecasts):
    cat, obs = masks()
    output = []
    for f in fields(mode)[k]:
        q = int(f["q"])
        t, y = readcurve(f)
        if len(t) < 100:
            continue
        y = (y / np.median(y, axis=0) - 1) * 1e6
        ok = keep(t, cat[k], obs)
        sigma = mad(np.diff(y[ok], axis=0), axis=0, scale="normal") / np.sqrt(2)
        for r in forecasts:
            p, e, d = [float(r[i]) for i in ["p", "e", "width"]]
            for c in np.unique(np.rint((t - e) / p).astype(int)):
                mid = e + c * p
                dt = t - mid
                good = ok & (abs(dt) < 3 * d)
                if good.sum() < 11:
                    continue
                u = dt[good] / d
                z = box(t[good] - mid, p, d)
                n = int((z > 0.5).sum())
                if n < 2 or min((u < -0.75).sum(), (u > 0.75).sum()) < 3:
                    continue
                for order in [1, 2, 3]:
                    A = np.column_stack([np.vander(u, order + 1), -z])
                    error = sigma
                    w = np.ones(len(z))
                    for step in range(5):
                        H = A.T * w
                        G = np.linalg.inv(H @ A)
                        beta = G @ H @ y[good]
                        noise = y[good] - A @ beta
                        sd = np.maximum(error, mad(noise, axis=0, scale="normal"))
                        w = 1 / np.maximum(1, np.max(abs(noise / sd), axis=1) / 3)
                    output.append(
                        dict(
                            kic=k,
                            stage=mode,
                            rank=r["rank"],
                            p=p,
                            order=order,
                            q=q,
                            cycle=c,
                            center=mid,
                            n=n,
                            depth=beta[-1, 0],
                            sap=beta[-1, 1],
                            err=sd[0] * G[-1, -1] ** 0.5,
                            esap=sd[1] * G[-1, -1] ** 0.5,
                        )
                    )
    return output


def report(rows):
    for rank in ["1", "2", "3"]:
        for order in [1, 2, 3]:
            a = [r for r in rows if str(r["rank"]) == rank and int(r["order"]) == order]
            if not a:
                continue
            vals = np.array(
                [[r[k] for k in ["depth", "sap", "err", "esap"]] for r in a], float
            )
            z, w = vals[:, :2], vals[:, 2:] ** -2
            mean = (w * z).sum(0) / w.sum(0)
            med = np.median(z, axis=0)
            print(
                rank,
                order,
                len(a),
                int((z.min(1) > 0).sum()),
                np.round(mean, 1),
                np.round(med),
                np.round(w.sum(0) ** -0.5, 1),
            )


def run(mode):
    k = "9963524"
    table = (
        source("turnpred.csv")
        if Path("turnpred.csv").exists() or not Path("pick/9963524.csv").exists()
        else source("pick/9963524.csv")
    )
    rows = [
        r for r in table if r["kic"] == k and r["mode"] == "whole" and r["sign"] == "1"
    ]
    assert len(rows) == 3
    a = measure(k, mode, rows)
    report(a)
    write("turn221" + mode + ".csv", a)


if __name__ == "__main__":
    run(sys.argv[1])
