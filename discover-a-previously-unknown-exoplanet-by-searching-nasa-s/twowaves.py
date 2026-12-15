"""Can variations at the two published frequencies reproduce KOI-1546's held dips?"""

from beatprofile import known, leg, path, np, contrast
from beatlist import read, write
from collections import defaultdict


def basis(t, periods, order):
    # Piecewise linear baseline, knots every ~2.5 days.
    length = np.ptp(t)
    n = int(np.ceil(length / 2.5))
    x = (t - t.min()) * n / length
    A = [np.maximum(0, 1 - abs(x - i)) for i in range(n + 1)]
    for p in periods:
        for k in range(1, order + 1):
            u = 2 * np.pi * (t - 800) * k / p
            A.extend([np.cos(u), np.sin(u)])
    return np.column_stack(A)


def model(t, y, use, periods, order):
    A = basis(t, periods, order)
    base = use.copy()
    for i in range(4):
        c = np.linalg.lstsq(A[base], y[base], rcond=1e-8)[0]
        resid = y - A @ c
        if i == 3:
            break
        center = np.median(resid[use], axis=0)
        width = np.median(abs(resid[use] - center), axis=0) * 1.4826
        base = use & (abs(resid - center) < width * 5).all(axis=1)
    return y - resid


def summarize(a):
    for r in (1, 2, 3):
        for label in ("slow", "anchor", "cross", "both", "smooth", "detail"):
            b = [v for v in a if v["rank"] == r and v["model"] == label]

            def stats(key):
                vals = np.array([v[key] for v in b])
                return (
                    round(vals.mean(), 1),
                    round(vals.std(ddof=1) / np.sqrt(len(vals)), 1),
                )

            print(
                r,
                label,
                len(b),
                stats("pdc"),
                stats("remain"),
                stats("raw_remain"),
                round(np.mean([v["injected"] for v in b]), 1),
            )


def run():
    k = "5475431"
    cycle, phase, masks = known(k)
    anchor = masks[0][0]
    other = 0.911694
    print(
        "mask",
        masks,
        "beat",
        1 / abs(1 / anchor - 1 / other),
        "harmonic",
        1 / (1 / anchor + 1 / other),
    )
    forecasts = {
        int(r["rank"]): r
        for r in read("beattest.csv")
        if r["kic"] == k and r["sign"] == "1"
    }
    data = defaultdict(list)
    for row in read("beatevents.csv"):
        if row["kic"] == k and row["sign"] == "1":
            data[int(row["rank"]), int(row["q"])].append(float(row["t"]))
    out = []
    for (rank, q), times in sorted(data.items()):
        assert leg(q) == "test"
        u = np.array(times)
        r = forecasts[rank]
        d, p, e, mode = [float(r[c]) for c in ("width", "period", "epoch", "mode")]
        with np.load(path(k, q)) as f:
            t, y = f["t"], f["y"].T.astype(float)
        keep = np.ones(len(t), bool)
        for per, epoch, half in masks:
            keep &= abs((t - epoch + per / 2) % per - per / 2) > half
        t, y = t[keep], y[keep]
        y = (y / np.median(y, axis=0) - 1) * 1e6
        # Leave out all predicted centers including those without two shoulders.
        unwarped = e + p * np.rint((t - e) / p)
        tc = unwarped - mode * d * np.sin(2 * np.pi * (unwarped - 800) / cycle + phase)
        use = abs(t - tc) > 0.70 * d
        injection = -200 * (abs(t - tc) < 0.5 * d).astype(float)[:, None]
        assert not injection[use].any()
        ok, raw = contrast(t, y, u, d)
        assert ok.all()
        _, added = contrast(t, y + injection, u, d)
        for label, periods, order in [
            ("slow", [], 0),
            ("anchor", [anchor], 4),
            ("cross", [other], 4),
            ("both", [other, anchor], 4),
            ("smooth", [other, anchor], 2),
            ("detail", [other, anchor], 8),
        ]:
            pred = model(t, y, use, periods, order)
            _, bg = contrast(t, pred, u, d)
            for i, mid in enumerate(u):
                out.append(
                    dict(
                        rank=rank,
                        q=q,
                        mid=mid,
                        model=label,
                        pdc=raw[i, 0],
                        synthetic=bg[i, 0],
                        remain=raw[i, 0] - bg[i, 0],
                        raw=raw[i, 1],
                        raw_synthetic=bg[i, 1],
                        raw_remain=raw[i, 1] - bg[i, 1],
                        injected=added[i, 0] - raw[i, 0],
                    )
                )
    write("twowaves.csv", out)
    summarize(out)


if __name__ == "__main__":
    run()
