"""Check two training signals that resisted sinusoidal subtraction."""

from emberbridge import np, retrieve, read, base, write, profile, day
from emberoutside import measure


def events(r):
    t, y, meta, sha = retrieve(r["file"])
    assert sha == r["sha"]
    p, e, d = [float(r[k]) for k in ("period", "epoch", "duration")]
    width = round(d * day)
    assert abs(measure(t, y, [r])[0][0] - float(r["score"])) < 1.0e-5
    # Replace strong up-spikes only, keep the same sample and test windows.
    new = y.copy()
    from scipy.ndimage import median_filter
    from scipy.stats import median_abs_deviation as mad

    local = median_filter(y, size=(63, 1))
    z = (y - local) / mad(y - local, scale="normal", axis=0)
    bad = z[:, 0] > 8
    print(r["tic"], sum(bad), round(float(r["score"]), 3), flush=True)
    new[bad] = local[bad]
    print("rescore", measure(t, new, [r])[0], flush=True)
    a, z, dep, ok = profile(t, y, width)
    idx = np.rint((t - t[0]) * day).astype(int)
    delta = round(width * 1.3)
    rows = []
    slices = []
    for j in np.unique(np.rint((t - e) / p).astype(int)):
        center = e + j * p
        m = round((center - t[0]) * day)
        if not 0 <= m < len(ok) or not ok[m]:
            continue
        x = (t - center) * 24
        values = dict(
            tic=r["tic"],
            cycle=j,
            time=center,
            seconds=width * 20,
            sap_loss=dep[m, 0],
            pdc_loss=dep[m, 1],
        )
        for label, a0 in [("left", -delta), ("core", 0), ("right", delta)]:
            q = idx - m + width // 2 - a0
            mask = (q >= 0) & (q < width)
            v = y[mask, 0]
            values[label + "_mean"] = v.mean()
            values[label + "_median"] = np.median(v)
            values[label + "_peak"] = v.max()
            values[label + "_flag"] = bad[mask].sum()
        rows.append(values)
        for b in range(-20, 21):
            q = abs(x - b * 0.15) < 0.075
            if q.sum() < 5:
                continue
            slices.append(
                dict(
                    tic=r["tic"],
                    cycle=j,
                    time=center,
                    minutes=9 * b,
                    n=q.sum(),
                    median=np.median(y[q, 0]),
                    peak=np.max(y[q, 0]),
                    pdc=np.median(y[q, 1]),
                )
            )
    return rows, slices


def broad(r):
    t, y, meta, sha = retrieve(r["file"])
    p, e = map(float, (r["period"], r["epoch"]))
    rows = []
    for j in np.unique(np.rint((t - e) / p).astype(int)):
        x = 24 * (t - e - j * p)
        u = (abs(x) < 5) & (abs(x) > 2.5)
        inside = abs(x - 0.75) < 0.65
        if min(sum(u & (x < 0)), sum(u & (x > 0)), sum(inside)) < 95:
            continue
        f = np.polyfit(x[u], y[u, 0], 1)
        norm = 1 - y[:, 0] / np.polyval(f, x)
        rows.append(
            dict(
                cycle=j,
                mid=e + j * p,
                base=f[1],
                samples=sum(inside),
                loss=np.median(norm[inside]),
            )
        )
    print("odd/even", [(r["cycle"], round(r["loss"], 4)) for r in rows], flush=True)
    write("emberbroad.csv", rows)


if __name__ == "__main__":
    records = read(base / "emberflareinput.csv")
    trend = []
    profile_data = []
    for r in records:
        a, b = events(r)
        trend.extend(a)
        profile_data.extend(b)
        if r["tic"] == "30714849":
            broad(r)
    write("emberflash.csv", trend)
    write("emberflashbins.csv", profile_data)
