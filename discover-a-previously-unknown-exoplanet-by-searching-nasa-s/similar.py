"""Two nearly equal trial periods in different hemispheres. Is the dimming narrow?"""

from compact109 import sector, cache, collect
from curve1860 import baseline, clean, read, write, np, base, LombScargle
from controls109 import inputs, targets
from scan109 import contrast
import sys


def fields():
    first = next(v for v in read(base / "sample109.csv") if v["toi"] == "1224")
    line, fs = next((s, f) for s, f in targets() if s.split()[0] == "229650439")
    k, m, *_ = inputs(line)
    second = dict(
        tic=k,
        toi="1438",
        train=" ".join(f for f in fs if f not in fs[1::3]),
        masks="|".join(",".join(map(str, v)) for v in m),
    )
    return [first, second]


def predict(s):
    if s["toi"] == "1224":
        rows = read(base / "predictions109.csv")
    else:
        rows = read(base / "training_control109.csv")
    q = next(
        r
        for r in rows
        if r["tic"] == s["tic"] and r["sign"] == "1" and r["rank"] == "1"
    )
    p, e, d = (float(q[c]) for c in ("period", "epoch", "width"))
    assert d == 0.06
    return p, e, d


def measures(s):
    cache.mkdir(exist_ok=True)
    stats = []
    ev = []
    out = []
    p, e, d = predict(s)
    for f in s["train"].split():
        collect(f)
        t, y = clean(s, f)
        info = dict(toi=s["toi"], sector=sector(f))
        spec = LombScargle(t, y[:, 0])
        freq = np.linspace(0.10, 5, 19600)
        z = spec.power(freq)
        stats.append(
            dict(
                **info,
                peak_days=1 / freq[z.argmax()],
                power=z.max(),
                half_period_power=spec.power(2 / p),
                period_power=spec.power(1 / p),
                range90=np.diff(np.percentile(y[:, 0], [5, 95]))[0],
            )
        )
        for label, period, epoch in [("dip", p, e), ("opposite", p, e + p / 2)]:
            for cycle in np.unique(np.rint((t - epoch) / period)):
                center = epoch + period * cycle
                keep = abs(t - center) < 0.32
                x = t[keep] - center
                if len(x) < 175:
                    continue
                yy = y[keep]
                a, ok = contrast(x, yy, np.array([0.0]), d)
                if not ok[0]:
                    continue
                inside = abs(x) < 0.5 * d
                outside = (abs(x) > 0.75 * d) & (abs(x) < 0.18)
                if min(sum(outside & (x > 0)), sum(outside & (x < 0))) < 50:
                    continue
                row = dict(**info, kind=label, center=center, corr=a[0, 0], raw=a[0, 1])
                for degree in (1, 3):
                    model = np.polynomial.polynomial.polyfit(
                        x[outside], yy[outside], degree
                    )
                    pred = np.polynomial.polynomial.polyval(x, model).T
                    v = pred - yy
                    mean = v[inside].mean(axis=0)
                    assert np.allclose(
                        mean, baseline(x, yy, inside, 0.75 * d, 0.18, degree), atol=1e-5
                    )
                    row["corr" + str(degree)], row["raw" + str(degree)] = mean
                    if label == "dip":
                        for j in range(-15, 15):
                            mask = (x >= j * 0.01) & (x < (j + 1) * 0.01)
                            if mask.sum() >= 4:
                                out.append(
                                    dict(
                                        **info,
                                        center=center,
                                        hours=(j + 0.5) * 0.24,
                                        degree=degree,
                                        flux=-v[mask, 0].mean(),
                                    )
                                )
                ev.append(row)
    return stats, ev, out


def report(stats, ev):
    for s in ("1224", "1438"):
        a = [r for r in stats if r["toi"] == s]
        print(
            s,
            len(a),
            "sectors",
            [
                round(np.median([float(r[k]) for r in a]), 6)
                for k in (
                    "peak_days",
                    "power",
                    "half_period_power",
                    "period_power",
                    "range90",
                )
            ],
        )
        for tag in ("dip", "opposite"):
            b = [r for r in ev if r["toi"] == s and r["kind"] == tag]
            print(tag, len(b), end=" ")
            for k in ["corr", "raw", "corr1", "raw1", "corr3", "raw3"]:
                y = np.array([float(r[k]) for r in b])
                print(
                    k,
                    round(y.mean(), 1),
                    round(y.std(ddof=1) / np.sqrt(len(y)), 1),
                    end="  ",
                )
            print()


if __name__ == "__main__":
    if "--offline" in sys.argv:
        report(read(base / "similarstars.csv"), read(base / "similarwindows.csv"))
    else:
        a, b, c = [sum(lists, []) for lists in zip(*(measures(v) for v in fields()))]
        write("similarstars.csv", a)
        write("similarwindows.csv", b)
        write("similarsample.csv", c)
        report(a, b)
