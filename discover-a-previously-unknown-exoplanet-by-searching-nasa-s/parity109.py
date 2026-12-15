"""Predict the brightness at a dip using adjacent half orbits as a stellar template."""

from similar import np, read, write, clean, sector, fields, predict, base
import sys


def windows(t, y, p, e, d):
    # Sample triplets on a common two-minute grid, allowing short timing offsets
    # but never bridging a missing exposure. Require both flanking half cycles.
    n = np.arange(
        np.ceil((t[0] - e + 0.5 * p) / p), 1 + np.floor((t[-1] - e - 0.5 * p) / p)
    )
    x = np.arange(-130, 131) / 720
    when = e + p * n[:, None, None] + p * np.array([-0.5, 0, 0.5])[None, :, None] + x
    i = np.searchsorted(t, when)
    i = np.clip(i, 1, len(t) - 1)
    use = ((t[i] - t[i - 1]) < 1.6 / 720) & (when >= t[0]) & (when <= t[-1])
    w = (when - t[i - 1]) / (t[i] - t[i - 1])
    yy = y[i - 1] * (1 - w[..., None]) + y[i] * w[..., None]
    # Sign the residual so a central dip is positive.
    amp = (yy[:, 0] + yy[:, 2]) / 2 - yy[:, 1]
    keep = use.all(axis=1)
    mid = abs(x) < d / 2
    outside = (abs(x) > 0.75 * d) & (abs(x) < 0.16)
    for j, cycle in enumerate(n):
        side = keep[j] & outside
        center = keep[j] & mid
        if (
            min((side & (x < 0)).sum(), (side & (x > 0)).sum()) < 34
            or center.sum() < 26
        ):
            continue
        line = np.polynomial.polynomial.polyfit(x[side], amp[j, side], 1)
        res = amp[j] - np.polynomial.polynomial.polyval(x, line).T
        z = res[center].mean(axis=0)
        direct = -yy[j, :, :, 0].T
        raw_line = np.polynomial.polynomial.polyfit(x[side], direct[side], 1)
        parts = (
            direct[center] - np.polynomial.polynomial.polyval(x[center], raw_line).T
        ).mean(axis=0)
        assert abs(z[0] - (parts[1] - 0.5 * (parts[0] + parts[2]))) < 1.0e-6
        yield dict(
            btjd=e + cycle * p,
            corr=z[0],
            raw=z[1],
            points=int(center.sum()),
            before=parts[0],
            on=parts[1],
            after=parts[2],
        )


def experiment(row):
    p, e, d = predict(row)
    series = [(sector(f), *clean(row, f)) for f in row["train"].split()]
    ev = []
    shifts = []
    for i in range(100):
        a = []
        for s, t, y in series:
            for w in windows(t, y, p, e + i * p / 100, d):
                a.append(dict(toi=row["toi"], sector=s, **w))
        if not i:
            ev = a
        if len(a) < 4:
            continue
        cuts = sorted(set(v["sector"] for v in a))
        vals = np.array([[v["corr"], v["raw"]] for v in a])
        sec = np.array([v["sector"] for v in a])
        sep = np.array([vals[sec == s].mean(axis=0) for s in cuts])
        sd = sep.std(axis=0, ddof=1) / np.sqrt(len(sep))
        shifts.append(
            dict(
                toi=row["toi"],
                phase=i / 100,
                n=len(a),
                sectors=len(cuts),
                corr=vals[:, 0].mean(),
                raw=vals[:, 1].mean(),
                by_sector=sep[:, 0].mean(),
                se=sd[0],
                pos=int((sep[:, 0] > 0).sum()),
                raw_by_sector=sep[:, 1].mean(),
                raw_se=sd[1],
            )
        )
    return ev, shifts


def report(rows):
    for name in ("1224", "1438"):
        a = [r for r in rows if r["toi"] == name]
        print(name, len(a), a[0])
        for field in ("by_sector", "raw_by_sector"):
            order = sorted(a, key=lambda r: -float(r[field]))
            print(field, order.index(a[0]) + 1, [r["phase"] for r in order[:5]])


if __name__ == "__main__":
    if "--offline" in sys.argv:
        report(read(base / "parity109.csv"))
    else:
        events, shifts = [
            sum(parts, []) for parts in zip(*(experiment(r) for r in fields()))
        ]
        write("parity109.csv", shifts)
        write("half109.csv", events)
        report(shifts)
