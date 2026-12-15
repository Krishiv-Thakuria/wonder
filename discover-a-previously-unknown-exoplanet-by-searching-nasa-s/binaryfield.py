"""Use only the deeper eclipse to refine the common period and predict the other one."""

from binarydepth import predicted, read, write, load, sector, np, sys
from collections import defaultdict


def score(events):
    y = np.array([[r["corrected"], r["raw"]] for r in events])
    return float(np.median(y.min(1)))


def run():
    hosts = {r["epic"]: r for r in read("backhosts.csv")}
    by = defaultdict(list)
    for v in read("backbinary.csv"):
        by[v["epic"]].append(v)
    detail = []
    stats = []
    curve = []
    for k, pair in by.items():
        obs = {sector(f): load(f) for f in hosts[k]["tess"].split()}
        a, b = sorted(pair, key=lambda v: -float(v["depth"]))
        pa, ea, da = [float(a[c]) for c in ["p", "e", "dur_h"]]
        eb, db = [float(b[c]) for c in ["e", "dur_h"]]
        da /= 24
        db /= 24
        n = (max(t[-1] for t, _ in obs.values() if len(t) > 0) - ea) / pa
        step = da / n
        # The range of *centers* stays away from the second predicted eclipse.
        sep = abs((ea - eb + pa / 2) % pa - pa / 2)
        radius = min(3.5, max(0, (sep - 1.7 * (da + db)) / da))
        options = []
        sizes = []
        for u in np.linspace(-radius, radius, 281):
            p = pa + u * step
            ev = predicted(k, a["entry"], "primary", p, ea, da, obs)
            if len(ev) > 0:
                options.append((score(ev), p, ev))
                sizes.append(len(ev))
        minimum = max(3, 0.8 * max(sizes))
        power, p, train = max(
            (q for q in options if len(q[2]) >= minimum), key=lambda q: q[0]
        )
        test = predicted(k, b["entry"], "secondary", p, eb, db, obs)
        detail += train + test
        for r, events in [(a, train), (b, test)]:
            s = np.array([[v["corrected"], v["raw"]] for v in events])
            stats.append(
                dict(
                    epic=k,
                    entry=r["entry"],
                    group=events[0]["kind"],
                    period=p,
                    delta_sec=(p - pa) * 86400,
                    n=len(events),
                    pos=int(sum(s.min(1) > 0)),
                    corrected=s[:, 0].mean(),
                    raw=s[:, 1].mean(),
                    ce=s[:, 0].std(ddof=1) / np.sqrt(len(s)),
                    re=s[:, 1].std(ddof=1) / np.sqrt(len(s)),
                    median_c=np.median(s[:, 0]),
                    median_r=np.median(s[:, 1]),
                )
            )
        for r, events in [(a, train), (b, test)]:
            for ev in events:
                t, y = obs[ev["sector"]]
                u = ev["center"]
                d = ev["duration"]
                i, j = np.searchsorted(t, [u - 1.65 * d, u + 1.65 * d])
                x = (t[i:j] - u) / d
                val = y[i:j]
                w = (abs(x) > 0.77) & (abs(x) < 1.65)
                l, c = np.polyfit(x[w], val[w], 1)
                z = val - (x[:, None] * l + c)
                for ix in range(-12, 12):
                    ok = (x >= ix / 8) & (x < (ix + 1) / 8)
                    if not ok.any():
                        continue
                    curve.append(
                        dict(
                            epic=k,
                            entry=r["entry"],
                            kind=ev["kind"],
                            cycle=ev["cycle"],
                            sector=ev["sector"],
                            bin=ix,
                            phase=(ix + 0.5) / 8,
                            minutes=(ix + 0.5) / 8 * d * 1440,
                            n=int(ok.sum()),
                            corrected=np.mean(z[ok, 0]),
                            raw=np.mean(z[ok, 1]),
                        )
                    )
    write("binaryfits.csv", stats)
    write("binarytimes.csv", detail)
    write("binaryshape.csv", curve)


def check():
    pairs = {v["entry"]: v for v in read("backbinary.csv")}
    by = defaultdict(list)
    for v in read("binarytimes.csv"):
        by[v["entry"]].append(v)
    for v in read("binaryfits.csv"):
        k = v["entry"]
        q = pairs[k]
        y = np.array([[float(r[f]) for f in ["corrected", "raw"]] for r in by[k]])
        for r in by[k]:
            assert float(r["e"]) == float(q["e"]) and r["p"] == v["period"]
            assert (
                abs(
                    float(r["center"])
                    - float(q["e"])
                    - int(r["cycle"]) * float(v["period"])
                )
                < 1e-8
            )
        assert len(y) == int(v["n"]) and sum(y.min(1) > 0) == int(v["pos"])
        for x, keys in [
            (y.mean(0), ["corrected", "raw"]),
            (np.median(y, 0), ["median_c", "median_r"]),
            (y.std(0, ddof=1) / np.sqrt(len(y)), ["ce", "re"]),
        ]:
            assert np.allclose(x, [float(v[f]) for f in keys])
        print(
            v["epic"],
            k,
            v["group"],
            round(float(v["delta_sec"]), 3),
            v["pos"],
            len(y),
            *np.rint(y.mean(0)).astype(int),
            "SE",
            *np.rint(y.std(0, ddof=1) / np.sqrt(len(y))).astype(int),
        )


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        run()
    check()
