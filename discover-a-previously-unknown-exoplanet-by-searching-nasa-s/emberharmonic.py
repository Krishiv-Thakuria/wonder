"""Predict 16 apparent clocks with stellar modes learned entirely outside their windows."""

from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

from emberbridge import base, day, np, profile, read, retrieve, write
from emberrun import selected
from emberscan import control, refine
from g29scan import learned


def locate(t, r):
    p, e, d = [float(r[k]) for k in ["period", "epoch", "duration"]]
    w = round(d * day)
    c = np.arange(np.floor((t[0] - e) / p) - 1, np.ceil((t[-1] - e) / p) + 2)
    center = np.rint((e + c * p - t[0]) * day + (0.5 if w % 2 == 0 else 0)).astype(int)
    return w, center


def training(t, rows):
    idx = np.rint((t - t[0]) * day).astype(int)
    n = idx[-1] + 1
    good = np.ones(n, bool)
    for r in rows:
        w, center = locate(t, r)
        k = round(1.3 * w) + w // 2 + 2
        for a in center:
            if 0 <= a < n:
                good[max(0, a - k) : a + k + 1] = False
    return good[idx]


def models(t, y, good, total=8):
    u = t - np.median(t)
    z = y - y[good].mean(0)
    angles = []
    modes = []
    residual = z.copy()
    for j in range(total):
        # Raw light curve fixes all frequencies. Estimate amplitudes separately.
        ls = LombScargle(u[good], residual[good, 0])
        f, power = ls.autopower(
            minimum_frequency=45,
            maximum_frequency=600,
            samples_per_peak=6,
            method="fast",
        )
        i = int(np.argmax(power))
        df = f[1] - f[0]
        a = minimize_scalar(
            lambda a, ls=ls: -ls.power(a, method="cython"),
            bounds=(f[i] - df, f[i] + df),
            method="bounded",
        ).x
        angles += [np.cos(2 * np.pi * a * u), np.sin(2 * np.pi * a * u)]
        x = np.column_stack([np.ones(len(t)), *angles])
        beta = np.linalg.lstsq(x[good], z[good], rcond=None)[0]
        residual = z - x @ beta
        modes.append(
            {
                "index": j + 1,
                "frequency": a,
                "seconds": 86400 / a,
                "power": power[i],
                "amp_raw": float(np.linalg.norm(beta[-2:, 0])),
                "amp_corr": float(np.linalg.norm(beta[-2:, 1])),
                "used": sum(good),
            }
        )
        yield modes, y - residual


def measure(t, y, rows):
    store = {}
    out = []
    for r in rows:
        w, ids = locate(t, r)
        if w not in store:
            store[w] = profile(t, y, w)
        val, _z, dep, ok = store[w]
        ids = ids[(ids >= 0) & (ids < len(val))]
        ids = ids[ok[ids]]
        hit = int(r["sign"]) * val[ids]
        score = hit.sum() / np.sqrt(len(ids))
        drop = (hit.sum() - max(hit)) / np.sqrt(len(ids) - 1)
        assert len(ids) == int(r["n"])
        out.append((min(score, drop + 1.4), *(int(r["sign"]) * dep[ids].mean(0))))
    return np.array(out)


def analyze(rows, tag):
    t, y, _metadata, sha = retrieve(rows[0]["file"])
    assert rows[0]["sha"] == sha
    good = training(t, rows)
    print(tag, len(t), good.sum(), flush=True)
    a = measure(t, y, rows)
    np.testing.assert_allclose(a[:, 0], [float(r["score"]) for r in rows], atol=1e-5)
    tab = []
    for modes, prediction in models(t, y, good):
        if len(modes) not in [1, 2, 4, 8]:
            continue
        b = measure(t, y - prediction, rows)
        print(
            len(modes),
            [round(x["seconds"], 3) for x in modes],
            np.round(b[:, 0].max(), 3),
            flush=True,
        )
        for i, r in enumerate(rows):
            p = float(r["period"])
            d = np.array([m["frequency"] * p for m in modes])
            j = np.argmin(abs(d - np.rint(d)))
            tab.append(
                {
                    "modes": len(modes),
                    "sign": r["sign"],
                    "rank": r["rank"],
                    "period": p,
                    "nearest": modes[j]["seconds"],
                    "cycles": d[j],
                    "slip": (d[j] - np.rint(d[j])) * (t[-1] - t[0]) / p,
                    "before": a[i, 0],
                    "after": b[i, 0],
                    "raw": a[i, 1],
                    "raw_left": b[i, 1],
                    "pdc": a[i, 2],
                    "pdc_left": b[i, 2],
                }
            )
    write(tag + "_modes.csv", modes)
    write(tag + "_fixed.csv", tab)
    again = refine(t, y - prediction)
    write(tag + "_scan.csv", again)
    print(
        "rescan",
        sum(selected(r) for r in again),
        max(r["score"] for r in again),
        flush=True,
    )


if __name__ == "__main__":
    import sys

    if "--control" in sys.argv:
        rows = read(base / "embercontrol.csv")
        t, y, _, sha = retrieve(control)
        for r in rows:
            r.update(file=control, sha=sha)
        analyze(rows, "rapidcontrol")
    elif "--learn" in sys.argv:
        rows = read(base / "rapid_input.csv")
        t, y, _, sha = retrieve(rows[0]["file"])
        assert sha == rows[0]["sha"]
        rows = refine(t, y, learned)
        write("rapid_learned.csv", rows)
        print(sum(selected(r) for r in rows), max(r["score"] for r in rows))
    else:
        analyze(read(base / "rapid_input.csv"), "rapid")
