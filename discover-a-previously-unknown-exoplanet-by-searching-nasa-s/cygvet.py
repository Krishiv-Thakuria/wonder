"""Recompute the entire unshifted bank by absolute cycle number, including stricter Kepler cuts."""

import sys

from cygprofile import clocks, durations, np, profiles, randoms, read, tick, write

cols = ["pdc", "sap", "pdc_line", "sap_line"]


def direct(table, waves, offset, keep=()):
    p, e = waves.T
    total = np.zeros((len(p), 2, 4, 4))
    count = np.zeros((len(p), 2, 4), int)
    available = count.copy()
    events = []
    for (mission, b, left, z, f), frac in zip(table, offset):
        m = int(mission == "T")
        right = left + len(z)
        start = int(np.floor(((left - e) / p).min() - frac)) - 1
        end = int(np.ceil(((right - e) / p).max() - frac)) + 1
        vis = np.zeros((len(p), 4), bool)
        for n in range(start, end):
            ix = np.floor((n + frac) * p + e + 0.5).astype(int) - left
            a = np.flatnonzero((ix >= 0) & (ix < len(z)))
            if not len(a):
                continue
            val = z[ix[a]]
            ok = (val[:, :, :2] != 0).any(2)
            total[a, m] += val * ok[:, :, None]
            count[a, m] += ok
            vis[a] |= ok
            for i in keep:
                if 0 <= ix[i] < len(z):
                    for j, d in enumerate(durations):
                        h = z[ix[i], j].astype(float)
                        if h[0] == h[1] == 0:
                            continue
                        events.append(
                            dict(
                                index=i,
                                mission=mission,
                                block=b,
                                width=d,
                                cycle=n,
                                time=((n + frac) * p[i] + e[i]) * tick,
                                **dict(zip(cols, h)),
                                **{
                                    "depth_" + k: v
                                    for k, v in zip(cols, f[ix[i], j, :4])
                                },
                            )
                        )
        available[:, m] += vis
    valid = ((count >= 3) & (available >= 2)).all(1)
    data = total / np.sqrt(np.maximum(1, count))[:, :, :, None]
    result = np.stack(
        [data[:, :, :, :2].min(axis=(1, 3)), -data[:, :, :, :2].max(axis=(1, 3))],
        axis=2,
    )
    return np.where(valid[:, :, None], result, -np.inf), data, count, available, events


def measure():
    bank = clocks()
    ref = read("cygrandom.csv")
    assert len(ref) == 8193
    ids = [0, 1, int(ref[0]["dip_index"]), int(ref[0]["rise_index"])]
    rows = []
    ev = []
    for strict in (False, True):
        table, info = profiles(strict)
        delta = randoms(8192, len(table))
        if strict:
            write("cygalt.csv", info)
        for draw in [0] if strict else [0, 1, 257, 4081, 8192]:
            power, data, count, vis, events = direct(
                table, bank, delta[draw], ids if not draw else []
            )
            for sign, s in enumerate(["dip", "rise"]):
                i, w = np.unravel_index(power[:, :, sign].argmax(), power.shape[:2])
                if not strict:
                    r = ref[draw]
                    assert (i, w) == (int(r[s + "_index"]), int(r[s + "_w"]))
                    np.testing.assert_allclose(
                        power[i, w, sign], float(r[s]), atol=1.0e-8
                    )
            if draw:
                continue
            print("strict", strict, "best", power.max(axis=(0, 1)))
            for v in events:
                ev.append(dict(strict=int(strict), **v))
            for i in ids:
                for w, d in enumerate(durations):
                    for m, label in enumerate(["K", "T"]):
                        rows.append(
                            dict(
                                strict=int(strict),
                                index=i,
                                width=d,
                                mission=label,
                                n=count[i, m, w],
                                available=vis[i, m, w],
                                **dict(zip(cols, data[i, m, w])),
                            )
                        )
    write("cygselected.csv", rows)
    write("cygevents.csv", ev)


def audit():
    bank = clocks()
    ref = read("cygrandom.csv")
    rows = read("cygselected.csv")
    events = read("cygevents.csv")
    assert [int(v["draw"]) for v in ref] == list(range(8193))
    upper = np.array([max(float(r["dip"]), float(r["rise"])) for r in ref[1:]])
    for r in rows:
        part = [
            x
            for x in events
            if all(r[k] == x[k] for k in ("strict", "index", "mission", "width"))
        ]
        assert len(part) == int(r["n"]) and len(set(e["block"] for e in part)) == int(
            r["available"]
        )
        assert len({e["cycle"] for e in part}) == len(part)
        p, e = bank[int(r["index"])] * tick
        assert all(
            abs(float(x["time"]) - e - int(x["cycle"]) * p) < 1.0e-7 for x in part
        )
        z = np.array([[x[k] for k in cols] for x in part], float).reshape(-1, 4)
        np.testing.assert_allclose(
            z.sum(0) / np.sqrt(max(1, len(z))), [float(r[k]) for k in cols], atol=1.0e-8
        )
    for sgn, label in [(1, "dip"), (-1, "rise")]:
        row = ref[0]
        i = row[label + "_index"]
        d = durations[int(row[label + "_w"])]
        print(label, i, d, float(row[label]), sum(upper >= float(row[label]) - 1.0e-8))
        for strict in ("0", "1"):
            g = [
                x
                for x in rows
                if x["index"] == i and float(x["width"]) == d and x["strict"] == strict
            ]
            scores = np.array([[float(x[k]) for k in cols] for x in g]) * sgn
            if strict == "0":
                assert abs(scores[:, :2].min() - float(row[label])) < 1.0e-8
            print(strict, [int(x["n"]) for x in g], np.round(scores, 2))
    print("99th", np.percentile(upper, 99))


if __name__ == "__main__":
    if "--measure" in sys.argv:
        measure()
    audit()
