"""Detect stellar clock slips in the detached-binary survey from training visits."""

from pairscan import np, sys, raw, systems, geometry, rows, write
from scipy.ndimage import gaussian_filter1d
from twinclean import centered


def free_center(v, t, y):
    x = (t - v["e"]) / v["p"]
    j = np.rint(x * 500).astype(int) % 500
    order = np.argsort(j)
    a = np.searchsorted(j[order], np.arange(501))
    curve = np.array(
        [
            np.median(y[order[i:h], 1]) if h > i else np.nan
            for i, h in zip(a[:-1], a[1:])
        ]
    )
    k = np.arange(500)
    use = np.isfinite(curve)
    smooth = gaussian_filter1d(
        np.interp(k, k[use], curve[use], period=500), 1.6, mode="wrap"
    )
    pos = smooth.argmin()
    d = centered((k - pos) / 500)
    base = np.median(smooth[(abs(d) > 0.08) & (abs(d) < 0.16)])
    dep = base - smooth
    peak = dep[pos]
    if peak < 3000:
        return None
    w = np.maximum(0, dep - 0.35 * peak) ** 1.5 * (abs(d) < 0.06)
    return float(np.median(x)), float(pos / 500 + np.average(d, weights=w)), float(peak)


def fold(v, obs):
    pts = []
    for s, t, y in obs:
        a = free_center(v, t, y)
        if a is not None:
            pts.append((s, *a))
    if len(pts) < 2:
        return
    sect, x, y, depth = np.array(pts).T
    # Permit the deeper minimum to switch between primary and secondary.
    # The catalog epoch is an anchor. Also favor small drifts for ambiguous aliases.
    maximum = max(1.0, max(abs(x)))
    drift = np.linspace(-1.25, 1.25, 5001)
    dph = 0.5 * centered(2 * (y - x * drift[:, None] / maximum))
    val = np.mean(np.minimum(abs(dph), 0.08) ** 2, axis=1) + (0.008 * drift) ** 2
    i = val.argmin()
    first = v["p"] * (1 + drift[i] / maximum)
    g, events = geometry(dict(v, p=first), obs)
    return first, g, events, pts


def distance(t, g):
    ph = (t - g["ep"]) / g["pb"]
    return np.minimum(abs(centered(ph)), abs(centered(ph - g["phase"])))


def survey(b):
    out = []
    stars = rows(f"pairstar{b}.csv")
    detail = []
    for row in stars:
        tic = row["tic"]
        original = {k: float(x) if k != "tic" else x for k, x in row.items()}
        v = next(v for v in systems(b) if v["tic"] == tic)
        obs = raw(v, "train")
        try:
            first, g, events, pts = fold(v, obs)
        except (AssertionError, ValueError, TypeError, np.linalg.LinAlgError):
            print("failed", tic)
            continue
        tests = []
        for s, x, y, d in pts:
            pos = v["e"] + (np.rint(x - y) + y) * v["p"]
            before = distance(pos, original)
            after = distance(pos, g)
            tests.append([float(before), float(after)])
            detail.append(
                dict(
                    tic=tic,
                    sector=s,
                    cycles=x,
                    phase=y,
                    depth=d,
                    t=pos,
                    before=before,
                    after=after,
                )
            )
        z = np.array(tests)
        a = np.count_nonzero(z[:, 0] > original["mask"])
        c = np.count_nonzero(z[:, 1] > g["mask"])
        out.append(
            dict(
                tic=tic,
                visits=len(pts),
                catalog=v["p"],
                previous=original["pb"],
                grid=first,
                refit=g["pb"],
                ep=g["ep"],
                phase=g["phase"],
                mask=g["mask"],
                maxmin=g["maxmin"],
                miss_before=a,
                miss_after=c,
                max_before=z[:, 0].max(),
                max_after=z[:, 1].max(),
            )
        )
        if a or c:
            print(tic, a, c, original["pb"], g["pb"], round(g["maxmin"], 3), flush=True)
    write(f"pairclock{b}.csv", out)
    write(f"paircenters{b}.csv", detail)
    print("checked", len(out), len(detail))


if __name__ == "__main__":
    survey(int(sys.argv[1]))
