"""Estimate the depth of a supposed transit after allowing a curved rotating baseline."""

from scan109 import read, write, base, clean, np, run
from repeat109 import check
from compact109 import sector, collect, cache
from astropy.timeseries import LombScargle
import sys


def baseline(x, y, mid, hole, edge, degree):
    outside = (abs(x) > hole) & (abs(x) < edge)
    if min((outside & (x < 0)).sum(), (outside & (x > 0)).sum()) < 33:
        return
    X = np.column_stack([(x / edge) ** j for j in range(degree + 1)])
    values = np.linalg.lstsq(X[outside], y[outside], rcond=None)[0]
    return (X[mid] @ values - y[mid]).mean(axis=0)


def summarize(events):
    for k in [
        "corr_ppm",
        "raw_ppm",
        "linear",
        "quadratic",
        "cubic",
        "raw_cubic",
        "short",
        "long",
        "injected",
    ]:
        v = np.array([float(r[k]) for r in events if r[k] != ""])
        print(
            k,
            len(v),
            round(v.mean(), 2),
            round(v.std(ddof=1) / np.sqrt(len(v)), 2),
            (v > 0).sum(),
        )
    effect = np.array(
        [float(r["injected"]) - float(r["cubic"]) for r in events if r["cubic"] != ""]
    )
    print("recovered injected increment", effect.mean())
    assert np.allclose(effect, 200.0, atol=0.01)


def measure():
    k = "202426247"
    r = next(v for v in read(base / "sample109.csv") if v["tic"] == k)
    if "--fetch" in sys.argv:
        cache.mkdir(exist_ok=True)
        for f in r["train"].split():
            collect(f)
    if "--search" in sys.argv:
        write("clocks1860.csv", run(r))
        pred = read("clocks1860.csv")
    else:
        pred = read(base / "clocks1860.csv")
    p, e, d = [float(pred[0][v]) for v in ("period", "epoch", "width")]
    _, ev = check(r, pred)
    chosen = [v for v in ev if v["sign"] == 1 and v["rank"] == "1"]
    assert len(chosen) == 28
    stats = []
    data = []
    fig = []
    for f in r["train"].split():
        t, y = clean(r, f)
        s = sector(f)
        ls = LombScargle(t, y[:, 0])
        freq = np.linspace(0.10, 1.0, 4800)
        z = ls.power(freq)
        stars = ls.model(t, 1 / p)
        stats.append(
            dict(
                sector=s,
                peak_days=1 / freq[z.argmax()],
                power=z.max(),
                at_trial=ls.power(1 / p),
                scatter=y[:, 0].std(),
                rotation_pp=stars.max() - stars.min(),
            )
        )
        for v in chosen:
            if v["sector"] != s:
                continue
            x = t - v["btjd"]
            cut = abs(x) < 0.55
            x, vv = x[cut], y[cut].copy()
            inside = abs(x) < d / 2
            assert inside.sum() >= 32
            row = dict(**v)
            for tag, edge, j in [
                ("linear", 0.30, 1),
                ("quadratic", 0.30, 2),
                ("cubic", 0.30, 3),
                ("short", 0.21, 2),
                ("long", 0.45, 3),
            ]:
                a = baseline(x, vv, inside, 0.70 * d, edge, j)
                row[tag] = a[0] if a is not None else ""
                if tag == "cubic":
                    row["raw_cubic"] = a[1] if a is not None else ""
                    inject = vv.copy()
                    inject[inside] -= 200
                    b = baseline(x, inject, inside, 0.70 * d, edge, j)
                    row["injected"] = b[0] if b is not None else ""
            data.append(row)
            ok = (abs(x) > 0.70 * d) & (abs(x) < 0.30)
            if min(sum(ok & (x < 0)), sum(ok & (x > 0))) < 33:
                continue
            for tag, degree in [("line", 1), ("curve", 3)]:
                fit = np.polynomial.polynomial.polyfit(x[ok], vv[ok, 0], degree)
                residual = vv[:, 0] - np.polynomial.polynomial.polyval(x, fit)
                for j in range(-18, 18):
                    take = (x >= j * 0.015) & (x < (j + 1) * 0.015)
                    if take.sum() < 4:
                        continue
                    fig.append(
                        dict(
                            sector=s,
                            time=v["btjd"],
                            model=tag,
                            hours=(j + 0.5) * 0.36,
                            flux=residual[take].mean(),
                        )
                    )
    write("curve1860.csv", data)
    write("rotation1860.csv", stats)
    write("profile1860.csv", fig)
    summarize(data)


if __name__ == "__main__":
    if "--offline" in sys.argv:
        summarize(read(base / "curve1860.csv"))
    else:
        measure()
