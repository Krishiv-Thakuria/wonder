"""Forecast from six new paths, retaining all of the earlier prediction windows."""

from cmcrossing import (
    stars,
    distances,
    stellar_light,
    profile,
    statekeys,
    np,
    source,
    write,
)
from cmnext import ep, pb, e, p, to_utc, fits, depth
from cmshape import array


def chosen(r):
    return (r["geometry"], r["group"]) in [
        ("KY", "plane"),
        ("Martin", "tilt"),
        ("Morales", "plane"),
        ("Morales", "tilt"),
    ]


def run():
    rows = [r for r in source("cmcrossing.csv") if r["sample"] == "all"]
    assert len(rows) == 6
    cycles = np.arange(75, 94)
    t = e + cycles[:, None] * p + np.arange(-1080, 1081) / 1440.0
    ok = abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047
    valid = np.array(list(map(chosen, rows)))
    previous = source("cmnextwindows.csv")
    profiles = []
    seasons = []
    events = []
    snapshots = []
    for r in rows:
        b = next(s for s in stars if s.name == r["geometry"])
        tag = dict(geometry=b.name, group=r["group"], consistent=int(chosen(r)))
        vec = array(r, statekeys)

        def curve(h):
            d = distances(b, t.ravel(), vec, h=h)
            return profile(b, d, float(r["earth"]), stellar_light(b)).reshape(
                2, *t.shape
            )

        z = curve(0.025)
        v = curve(0.0125)
        print(b.name, r["group"], "max step diff", round(abs(z - v).max(), 3))
        profiles.append(v.sum(0))
        for i, n in enumerate(cycles):
            seasons.append(
                dict(
                    **tag,
                    cycle=n,
                    peak=v[:, i].sum(0).max(),
                    unmasked_peak=v[:, i, ok[i]].sum(1).max(),
                    mins_over_100=int((v[:, i].sum(0) > 100).sum()),
                )
            )
        for i, n in enumerate(cycles):
            for k in (0, 1):
                q = v[k, i]
                g = np.flatnonzero(q > 100)
                assert q[0] == q[-1] == 0
                for part in np.split(g, np.flatnonzero(np.diff(g) > 1) + 1):
                    if not len(part):
                        continue
                    a = part[0]
                    c = part[-1]
                    m = part[np.argmax(q[part])]
                    off = part[ok[i, part]]
                    events.append(
                        dict(
                            **tag,
                            cycle=n,
                            star=k + 1,
                            first=t[i, a],
                            peak=t[i, m],
                            end=t[i, c],
                            minutes=len(part),
                            depth=q[m],
                            unmasked=len(off),
                            clear_depth=q[off].max(initial=0.0),
                            check_ppm=np.max(abs(z[k, i, part] - q[part])),
                        )
                    )
    times = to_utc([r[k] for r in events for k in ["first", "peak", "end"]]).reshape(
        -1, 3
    )
    for r, iso in zip(events, times):
        r.update(dict(zip(["first_utc", "peak_utc", "end_utc"], iso)))
    write("cmfuture.csv", events)
    write("cmfuturecycles.csv", seasons)
    z = np.array(profiles)
    priors = np.array(
        [
            depth(t.ravel(), r, h=0.025).sum(0).reshape(t.shape)
            for key, r in list(fits())[:12]
        ]
    )
    for a in previous:
        n = int(a["cycle"])
        i = int(n - cycles[0])
        idx = np.flatnonzero(
            (t[i] >= float(a["first"]) - 1.0e-8) & (t[i] <= float(a["end"]) + 1.0e-8)
        )
        assert len(idx) == int(a["minutes"])
        g = idx[len(idx) // 2]
        snapshots.append(
            dict(
                cycle=n,
                utc=a["mid_utc"],
                btjd=t[i, g],
                minutes=len(idx),
                prior_min=priors[:, i, g].min(),
                agree4=sum(z[valid, i, g] >= 700),
                agree6=sum(z[:, i, g] >= 700),
                low4=z[valid, i, g].min(),
                low6=z[:, i, g].min(),
                **{
                    r["geometry"] + "_" + r["group"]: j
                    for r, j in zip(rows, z[:, i, g])
                },
            )
        )
    write("cmfuturesamples.csv", snapshots)
    for r in snapshots:
        if r["cycle"] in (75, 81):
            print(r["utc"], r["agree4"], np.round(list(r.values())[-6:]))
    win = []
    for i, n in enumerate(cycles):
        a = z[valid, i].min(0)
        b = z[:, i].min(0)
        low = np.minimum(a, priors[:, i].min(0))
        g = np.flatnonzero((low >= 700) & ok[i])
        for v in np.split(g, np.flatnonzero(np.diff(g) > 1) + 1):
            if len(v) < 2:
                continue
            first, mid, end = to_utc(t[i, v[[0, len(v) // 2, -1]]])
            win.append(
                dict(
                    cycle=n,
                    start_utc=first,
                    mid_utc=mid,
                    end_utc=end,
                    minutes=len(v),
                    low=low[v].min(),
                    all_six_min=b[v].min(),
                )
            )
    print(len(win), "windows")
    if win:
        write("cmfuturewindows.csv", win)


if __name__ == "__main__":
    run()
