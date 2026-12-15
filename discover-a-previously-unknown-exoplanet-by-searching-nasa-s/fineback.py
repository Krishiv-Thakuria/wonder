"""Refine an orbital clock from the TESS series alone, then check on earlier K2 campaigns."""

import sys
from backward import np, read, base, write, k2fixed, extract, sector
from compact109 import load
from k2search import mask
from scipy.stats import median_abs_deviation


def untrim(row, control):
    sectors = {}
    for f in row["tess"].split():
        t, y = load(f)
        if not control:
            sel = mask(t, row)
            t, y = t[sel], y[sel]
        if len(t) < 800:
            continue
        sectors[sector(f)] = (t, y[:, 0])
    return sectors


def center(series, q):
    p, e, d = [float(q[k]) for k in ("period", "epoch", "width")]
    sign = int(q["sign"])
    span = float(q["baseline"])
    cycles = []
    effects = []
    weights = []
    # A narrow grid of timing offsets within each event. Refit only the
    # epoch and period shared by all events, with the original duration.
    lag = np.linspace(-0.48, 0.48, 49)
    for t, y in series.values():
        scale = max(1.0, median_abs_deviation(np.diff(y), scale="normal") / np.sqrt(2))
        for n in np.unique(np.rint((t - e) / p)):
            t0 = e + n * p
            low, hi = np.searchsorted(t, [t0 - 1.9 * d, t0 + 1.9 * d])
            x = (t[low:hi] - t0) / d
            v = y[low:hi]
            if (abs(x) < 0.5).sum() < d * 720 * 0.4:
                continue
            outer = abs(x) > 1.06
            if min((outer & (x < 0)).sum(), (outer & (x > 0)).sum()) < max(
                7, d * 720 * 0.24
            ):
                continue
            X = np.column_stack([np.ones(len(x)), x])
            keep = outer.copy()
            for _ in range(2):
                fit = np.linalg.lstsq(X[keep], v[keep], rcond=None)[0]
                resid = X @ fit - v
                keep = outer & (
                    abs(resid)
                    < max(
                        5 * scale,
                        4 * median_abs_deviation(resid[outer], scale="normal"),
                    )
                )
            use = abs(x) < 1.06
            z = np.clip(resid[use] / scale, -14, 14) * sign
            model = np.clip((0.60 - abs(x[use, None] - lag)) / 0.20, 0, 1)
            effects.append((model.T @ z) / scale)
            weights.append((model**2).sum(axis=0) / scale**2)
            cycles.append(n)
    if len(cycles) < 4:
        return dict(
            **q,
            start_offset=0.0,
            end_offset=0.0,
            refit_windows=len(cycles),
            depth="",
            fit_score="",
        )
    a, b = np.meshgrid(lag[::2], lag[::2])
    fraction = np.array(cycles)[:, None] * p / span
    shift = (1 - fraction) * a.ravel() + fraction * b.ravel()
    ids = np.clip(np.rint((shift + 0.48) * 50).astype(int), 0, len(lag) - 1)
    rows = np.arange(len(cycles))[:, None]
    dot = np.array(effects)[rows, ids].sum(axis=0)
    norm = np.maximum(1e-18, np.array(weights)[rows, ids].sum(axis=0))
    score = dot / np.sqrt(norm)
    i = score.argmax()
    change1 = d * a.ravel()[i]
    change2 = d * b.ravel()[i]
    return dict(
        q,
        period=p * (1 + (change2 - change1) / span),
        epoch=e + change1,
        start_offset=change1,
        end_offset=change2,
        refit_windows=len(cycles),
        depth=dot[i] / norm[i],
        fit_score=score[i],
    )


def report(records):
    for col in ("original", "refit", "published"):
        covered = [q for q in records if int(q[col + "_n"]) >= 3]
        print(
            col,
            "3+ windows",
            len(covered),
            "PDC >=3",
            sum(float(q[col + "_pdc"]) >= 3 for q in covered),
            "both >=3",
            sum(float(q[col + "_lower"]) >= 3 for q in covered),
        )
    print(
        "median error",
        *[
            np.median([float(q[k + "_minutes"]) for q in records])
            for k in ("original", "refit")
        ],
    )


def calibrate():
    targets = {r["epic"]: r for r in read(base / "twohosts.csv")}
    controls = read("backknown.csv")
    records = []
    for q in controls:
        if q["first_tess"] != "1":
            continue
        row = targets[q["epic"]]
        k = int(q["campaign"])
        series = untrim(row, True)
        refined = center(series, q)
        data, _ = extract(row, k, True, False)
        t = np.median(data[0])
        default = [
            r
            for r in read(base / "k2clocks.csv")
            if r["epic"] == q["epic"] and r["default"] == "1"
        ]
        if len(default) != 1:
            continue
        p, e = float(default[0]["period"]), float(default[0]["epoch"])
        published = dict(q, period=p, epoch=e)
        vals = dict(
            star=q["star"],
            epic=q["epic"],
            duration=q["width"],
            p0=q["period"],
            e0=q["epoch"],
            p1=refined["period"],
            e1=refined["epoch"],
            reference=p,
            t0=e,
            depth=refined["depth"],
        )
        ref = e + p * round((t - e) / p)
        for tag, info in [
            ("original", q),
            ("refit", refined),
            ("published", published),
        ]:
            ph, ep = map(float, [info["period"], info["epoch"]])
            diff = abs((ref - ep + ph / 2) % ph - ph / 2) * 1440
            z = k2fixed(data, info)
            n = len(z)
            sc = z.sum(axis=0) / np.sqrt(max(1, n))
            for key, v in dict(
                minutes=diff, n=n, pdc=sc[0], aperture=sc[1], lower=sc.min()
            ).items():
                vals[tag + "_" + key] = v
        print(
            q["star"],
            *(
                round(vals[k], 2)
                for k in [
                    "original_minutes",
                    "refit_minutes",
                    "original_pdc",
                    "refit_pdc",
                    "published_pdc",
                ]
            ),
            flush=True,
        )
        records.append(vals)
    write("backprecise.csv", records)
    report(records)


if __name__ == "__main__":
    if "--offline" in sys.argv:
        report(read(base / "backprecise.csv"))
    else:
        calibrate()
