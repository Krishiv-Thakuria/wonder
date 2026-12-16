"""Do flashes in the comparison windows manufacture apparent 6.32-day dips?"""

from emberbridge import base, np, read, retrieve, write, Path, day, profile
from emberscan import control
from emberharmonic import locate


def measure(name, t, y, r):
    w, idx = locate(t, r)
    val, z, dep, ok = profile(t, y, w)
    events = []
    trace = []
    grid = np.rint((t - t[0]) * day).astype(int)
    dist = round(1.3 * w)
    for i in idx:
        if not 0 <= i < len(ok) or not ok[i]:
            continue
        mid = i - (0.5 if w % 2 == 0 else 0)
        delta = grid - mid

        def avg(off):
            m = abs(delta - off) < w * 0.5
            return np.mean(y[m], 0)

        before, center, after = [avg(off) for off in [-dist, 0, dist]]
        sky = (abs(delta) >= 2.5 * w) & (abs(delta) < 5.5 * w)
        ref = np.median(y[sky], axis=0)
        point = dict(
            name=name,
            sign=r["sign"],
            time=t[0] + mid / day,
            window=w * 20,
            score=val[i],
            raw_loss=dep[i, 0],
            corr_loss=dep[i, 1],
        )
        for j, key in enumerate(["sap", "pdc"]):
            for h, v in zip(
                ["prior", "core", "later", "far"], [before, center, after, ref]
            ):
                point[key + "_" + h] = v[j]
        events.append(point)
        if name != "control" and r["sign"] == "1":
            for k in np.flatnonzero(abs(delta) < 5.5 * w):
                trace.append(
                    dict(
                        when=point["time"],
                        minutes=delta[k] / 3,
                        time=t[k],
                        sap=y[k, 0],
                        pdc=y[k, 1],
                    )
                )
    return events, trace


def run():
    out = []
    a = []
    for name, f in [("WD2153", "glint2153_input.csv"), ("control", "embercontrol.csv")]:
        rows = read(base / f)
        t, y, meta, sha = retrieve(rows[0]["file"] if name != "control" else control)
        if name != "control":
            assert sha == rows[0]["sha"]
        for sign in ["1", "-1"] if name != "control" else ["1"]:
            r = next(v for v in rows if v["sign"] == sign)
            events, trace = measure(name, t, y, r)
            assert len(events) == int(r["n"])
            print(name, sign, "period", r["period"], "n", len(events))
            for key in ["sap", "pdc"]:
                m = np.array(
                    [
                        [e[key + "_" + s] for s in ["prior", "core", "later", "far"]]
                        for e in events
                    ]
                )
                print(
                    key,
                    "below both",
                    sum(m[:, 1] < m[:, [0, 2]].min(1)),
                    "below far",
                    sum(m[:, 1] < m[:, 3]),
                    "median core - far",
                    np.median(m[:, 1] - m[:, 3]),
                )
                if name != "control":
                    print(np.round(m - m[:, 3:4], 1))
            a.extend(trace)
            out.extend(events)
    write("glint2153_events.csv", out)
    write("glint2153_trace.csv", a)


if __name__ == "__main__":
    run()
