"""Inspect both strongest signs in the second Kepler batch using local unbinned exposures."""

from sunrise import readcurve, mask, exposure, np, mad
from suncheck import box, write
from dawnload import source
from collections import Counter

ids = {"6587002": ("curve", 1), "7609553": ("ray", -1)}


def meta(k):
    method, sign = ids[k]
    a = next(
        r
        for r in source(method + "02_pred.csv")
        if r["kic"] == k and int(r["sign"]) == sign and r["rank"] == "1"
    )
    m = [r for r in source("dawnmasks.csv") if r["kic"] == k]
    files = [
        r
        for suffix in ["train", "check"]
        for r in source("dawn02_" + suffix + ".csv")
        if r["kic"] == k
    ]
    return a, m, files


def alternate(t, m, scale):
    keep = np.ones(len(t), bool)
    if scale > 0:
        for r in m:
            p, e, d = [float(r[k]) for k in ["p", "t", "dur"]]
            keep &= abs((t - e + 0.5 * p) % p - 0.5 * p) > min(
                0.2 * p, scale * d / 24 + exposure
            )
    if scale == 1.1:
        assert np.array_equal(keep, mask(t, m))
    return keep


def segments(k, save):
    r, m, files = meta(k)
    p, e, d = [float(r[v]) for v in ["p", "e", "width"]]
    reference = float(m[0]["p"])
    for f in files:
        t, y = readcurve(f)
        y = (y / np.median(y, axis=0) - 1) * 1.0e6
        noise = mad(np.diff(y, axis=0), scale="normal", axis=0) / np.sqrt(2)
        for n in range(
            int(np.ceil((t[0] - e) / p)), int(np.floor((t[-1] - e) / p)) + 1
        ):
            c = e + p * n
            ok = abs(t - c) < max(3.4 * d, 0.45)
            if ok.sum() < 10:
                continue
            x = t[ok] - c
            v = y[ok]
            z = box(x, p, d)
            if z.sum() <= 0:
                continue
            info = dict(
                kic=k,
                sample=f["sample"],
                q=f["q"],
                cycle=n,
                mid=c,
                phase_hours=(
                    (c - float(m[0]["t"]) + 0.5 * reference) % reference
                    - 0.5 * reference
                )
                * 24,
            )
            flags = np.column_stack([alternate(t[ok], m, s) for s in [0.6, 1.1, 1.65]])
            for dt, q, u, h in zip(x, v, z, flags):
                save.append(
                    dict(
                        **info,
                        dt=dt,
                        box=u,
                        pdc=q[0],
                        sap=q[1],
                        core=int(h[0]),
                        keep=int(h[1]),
                        large=int(h[2]),
                        sigp=noise[0],
                        sigs=noise[1],
                    )
                )
            yield info, x, v, z, flags, noise, d


def local(data):
    info, x, y, z, flag, noise, d = data
    out = []
    for j, name in enumerate(["none", "core", "keep", "large"]):
        ok = flag[:, j - 1] if j else np.ones(len(x), bool)
        left = ok & (x < -0.75 * d)
        right = ok & (x > 0.75 * d)
        if not (z[ok].sum() > 0.18 and min(left.sum(), right.sum()) >= 3):
            continue
        for order in [1, 2, 3]:
            A = np.column_stack(
                [np.vander(x[ok] / d, order + 1, increasing=True), -z[ok]]
            )
            # Simultaneous local fit. Robustly downweight large excursions.
            w = np.ones(ok.sum())
            for iteration in range(5):
                W = A.T * w
                G = np.linalg.inv(W @ A)
                beta = G @ W @ y[ok]
                resid = (y[ok] - A @ beta) / noise
                w = np.minimum(1.0, 2.5 / np.maximum(0.01, abs(resid).max(1)))
            a = beta[-1]
            err = np.sqrt(G[-1, -1]) * noise
            out.append(
                dict(
                    **info,
                    mask=name,
                    order=order,
                    cover=z[ok].sum() * exposure / d,
                    pdc=a[0],
                    sap=a[1],
                    err_pdc=err[0],
                    err_sap=err[1],
                )
            )
    return out


def combine(r):
    values = []
    for key in ["pdc", "sap"]:
        dep = np.array([v[key] for v in r])
        err = np.array([v["err_" + key] for v in r])
        wt = err**-2
        mean = wt @ dep / wt.sum()
        robust = np.median(dep)
        jk = (wt @ dep - wt * dep) / (wt.sum() - wt)
        values.extend([mean, robust, mean * np.sqrt(wt.sum()), jk.min(), jk.max()])
    return dict(
        n=len(r),
        coverage=np.median([v["cover"] for v in r]),
        faint=sum(min(v["pdc"], v["sap"]) > 0 for v in r),
        bright=sum(max(v["pdc"], v["sap"]) < 0 for v in r),
        **dict(
            zip(
                [
                    c + "_" + s
                    for c in ["pdc", "sap"]
                    for s in ["mean", "med", "z", "min", "max"]
                ],
                values,
            )
        ),
    )


def saved(k, cells):
    from itertools import groupby

    trial, _, _ = meta(k)
    rows = [v for v in source("daypairs_data.csv") if v["kic"] == k]
    for _, it in groupby(rows, key=lambda v: (v["sample"], v["q"], v["cycle"])):
        a = list(it)
        q = a[0]
        info = {
            key: q[key] for key in ["kic", "sample", "q", "cycle", "mid", "phase_hours"]
        }
        x, z = np.array([[float(r[key]) for key in ["dt", "box"]] for r in a]).T
        y = np.array([[float(r[key]) for key in ["pdc", "sap"]] for r in a])
        flag = np.array(
            [[int(r[key]) for key in ["core", "keep", "large"]] for r in a], dtype=bool
        )
        noise = np.array([float(q[key]) for key in ["sigp", "sigs"]])
        yield info, x, y, z, flag, noise, float(trial["width"])


def run():
    import sys

    reader = saved if "--saved" in sys.argv else segments
    out = []
    cells = []
    results = []
    for k in ids:
        for row in reader(k, cells):
            out.extend(local(row))
        for phase in ["all", "train", "check"]:
            for name in ["none", "core", "keep", "large"]:
                for order in [1, 2, 3]:
                    rows = [
                        v
                        for v in out
                        if v["kic"] == k
                        and (phase == "all" or phase == v["sample"])
                        and v["mask"] == name
                        and v["order"] == order
                    ]
                    if len(rows) < 2:
                        continue
                    q = combine(rows)
                    results.append(
                        dict(kic=k, sample=phase, mask=name, order=order, **q)
                    )
                    if order == 1:
                        print(
                            k,
                            phase,
                            name,
                            q["n"],
                            *[
                                round(q[h], 2)
                                for h in [
                                    "coverage",
                                    "pdc_mean",
                                    "pdc_med",
                                    "pdc_z",
                                    "sap_mean",
                                    "sap_z",
                                    "faint",
                                    "bright",
                                ]
                            ],
                        )
    write("daypairs.csv", results)
    write("daypairs_events.csv", out)
    if cells:
        write("daypairs_data.csv", cells)


if __name__ == "__main__":
    run()
