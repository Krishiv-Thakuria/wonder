"""Simultaneous comparison light on the same CCD at other binary cycles."""

from cmcontrol import samples, visits, np, ep, pb, profile, source, write, extract, mad
from collections import defaultdict
import sys


def measure():
    files = source("cmcontrolfiles.csv")
    model = source("cmshape.csv")[0]
    forecasts = source("cmcontrol.csv")
    out = []
    for sector in visits():
        refs = [r for r in files if int(r["sector"]) == sector]
        t, names, y = samples(sector, refs)
        for event in forecasts:
            if int(event["sector"]) != sector or event["column"] != "sap":
                continue
            u = float(event["peak"])
            ok = abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047
            elapsed = (t - u) / pb
            n = np.rint(elapsed).astype(int)
            v = ok & (abs(elapsed - n) * pb * 1440 < 130)
            tv = t[v]
            seg = n[v]
            template = profile(tv - seg * pb, 2.0, model)
            z = y[:, v]
            for dt in np.unique(seg):
                m = seg == dt
                x = (tv[m] - u - dt * pb) * 1440
                if m.sum() < 36:
                    continue
                for j, tic in enumerate(names):
                    q = extract(x, z[j, m, 1], template[m])
                    if q is None:
                        continue
                    out.append(
                        dict(
                            sector=sector,
                            star=event["star"],
                            tic=tic,
                            shift=dt,
                            depth=q[0],
                            noise=q[2],
                            n=q[3].sum(),
                        )
                    )
        print(sector, len(out), flush=True)
    write("cmneighbors.csv", out)


def review():
    data = source("cmneighbors.csv")
    first = source("cmcontrolall.csv")
    observed = {
        (v["sector"], v["star"], v["tic"]): float(v["drop"])
        for v in first
        if v["column"] == "sap"
    }
    field = defaultdict(dict)
    for v in data:
        field[v["sector"], v["star"], v["tic"]][int(v["shift"])] = float(v["depth"])
    keys = {k for k in field if 0 in field[k]}
    assert keys == set(observed)
    assert max(abs(field[k][0] - observed[k]) for k in keys) < 0.1
    rows = []
    for k in sorted(keys):
        dates = field[k]
        dist = np.array(list(dates.values()))
        rows.append(
            dict(
                sector=k[0],
                star=k[1],
                tic=k[2],
                n=len(dates),
                depth=dates[0],
                rank=(dist >= dates[0]).sum(),
                median=np.median(dist),
                sigma=mad(dist, scale="normal"),
            )
        )
    write("cmneighborsrank.csv", rows)
    for v in rows:
        if v["tic"] == "198212955" and v["sector"] in ("56", "86") and v["star"] == "2":
            print(v)
    # Use one shift per visit across both predicted crossings and all targets.
    # Keep only shifts with simultaneous support, including the target.
    rng = np.random.default_rng(462070)
    draws = 32768
    per = defaultdict(list)
    per["field"] = []
    for s in sorted({k[0] for k in keys}):
        use = sorted([k for k in keys if k[0] == s])
        joint = sorted(set.intersection(*(set(field[k]) for k in use)))
        print(s, len(joint), end=" / ")
        assert 0 in joint and len(joint) >= 5
        i = np.r_[joint.index(0), rng.integers(len(joint), size=draws)]
        for star in ["1", "2"]:
            ensemble = []
            for k in use:
                if k[1] != star:
                    continue
                d = np.array([field[k][j] for j in joint])
                if k[2] != "199574208":
                    ensemble.append(d)
                per[k[2]].append(d[i])
            per["field"].append(np.median(ensemble, axis=0)[i])
    results = []
    print()
    for tic in sorted(per):
        a = np.array(per[tic])
        z = a.mean(0)
        below = (a > 0).sum(0)
        d = dict(
            tic=tic,
            n=len(a),
            mean=z[0],
            median=np.median(a[:, 0]),
            positive=below[0],
            control=np.median(z[1:]),
            upper95=np.quantile(z[1:], 0.95),
            tail=(1 + (z[1:] >= z[0]).sum()) / len(z),
            signtail=(1 + (below[1:] >= below[0]).sum()) / len(z),
        )
        results.append(d)
        if tic in ("field", "199574208", "198212955"):
            print(tic, len(a), *[round(float(v), 5) for v in list(d.values())[2:]])
    write("cmneighborsummary.csv", results)


if __name__ == "__main__":
    if "--review" not in sys.argv:
        measure()
    review()
