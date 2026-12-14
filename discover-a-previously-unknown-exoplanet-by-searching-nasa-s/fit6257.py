"""Fit the timing and width of a repeating shape near the initial TOI-6257 clock.

Use fixed windows for all models, constant+linear baselines per event, and
sector noise estimated from the phase comparisons. Treat the fits as exploratory.
"""

from fold6257 import np, load, mask, fields, p, e, d, write
from scipy.optimize import minimize
import csv


def segments(group):
    scale = {}
    for r in csv.DictReader(open("windows6257_" + group + ".csv")):
        if r["clock"] == "new" and r["deg"] == "1" and r["col"] in ["corr", "raw"]:
            scale[int(r["sector"]), int(r["cycle"]), r["col"]] = float(r["scale"])
    result = []
    for f in fields(group):
        sec, t, y, dt = load(f, group)
        m = mask(t, 0)
        t, y = t[m], y[m, :2]
        for n in np.unique(np.rint((t - e) / p).astype(int)):
            if (sec, n, "corr") not in scale:
                continue
            z = 24 * (t - e - p * n)
            i = abs(z) < 2.3 * d * 24
            x = z[i]
            X = np.column_stack([np.ones(len(x)), x])
            Q = np.linalg.qr(X)[0]
            j = abs(x) >= 4.4
            sigma = [scale[sec, n, k] for k in ["corr", "raw"]]
            b = np.linalg.lstsq(X[j], y[i][j], rcond=None)[0]
            a = y[i] - X @ b
            result.append((sec, n, x, Q, a, dt * 24, sigma))
    return result


def arrays(segments, col):
    # Vectorize the projection on each window's two baseline terms.
    sec, n, x, Q, y, dt, sigma = zip(*segments)
    weights = np.array(sigma)[:, col]
    weights = np.maximum(weights, 0.60 * np.median(weights))
    index = np.repeat(np.arange(len(n)), [len(i) for i in x])
    x = np.concatenate(x)
    Q = np.vstack(Q)
    dt = np.array(dt)[index]
    cyc = np.array(n)[index]
    den = np.bincount(index, weights=(abs(x) < 2.52).astype(float))
    w = 1 / (np.square(weights[index]) * den[index])
    y = np.vstack(y)[:, col]

    def proj(a):
        return a - sum(q * np.bincount(index, weights=q * a)[index] for q in Q.T)

    z = proj(y)

    def calc(q, detail=False):
        offset, slope, dur = q
        center = offset + (cyc - 80) * slope / 80
        # Trapezoidal contacts broadened by cadence, width specified first to last.
        ingress = np.maximum(0.14 * dur, dt)
        h = proj(np.clip((dur / 2 - abs(x - center)) / ingress, 0, 1))
        depth = -np.bincount(index, weights=w * z * h)
        norm = np.bincount(index, weights=w * h * h)
        if detail:
            return depth / np.maximum(norm, 1e-12), norm
        return -depth.sum() / np.sqrt(max(1e-8, norm.sum()))

    return calc


def best(calc):
    start = min(
        ([t, u, z] for t in [-1, 0, 1] for u in [-0.8, 0, 0.8] for z in [3, 5, 6]),
        key=calc,
    )
    return minimize(
        calc,
        start,
        bounds=[(-1.8, 1.8), (-1.8, 1.8), (2.0, 7.0)],
        method="Powell",
        options={"xtol": 0.0001},
    ).x


def report(calc, q, group, col, origin):
    y, w = calc(q, True)
    mean = w @ y / w.sum()
    sig = np.sqrt(sum((w * (y - mean)) ** 2)) / w.sum() * np.sqrt(len(y) / (len(y) - 1))
    remove = np.argmax(y * w)
    row = dict(
        group=group,
        col=col,
        model=origin,
        n=len(y),
        positive=sum(y > 0),
        epoch=e + (q[0] - q[1]) / 24,
        period=p + q[1] / 80 / 24,
        midshift_hours=q[0],
        duration_hours=q[2],
        ppm=mean,
        scatter_err=sig,
        drop=(w @ y - y[remove] * w[remove]) / (w.sum() - w[remove]),
        score=-calc(q),
    )
    print(
        group,
        col,
        origin,
        len(y),
        sum(y > 0),
        *[
            round(float(row[k]), 6)
            for k in [
                "epoch",
                "period",
                "duration_hours",
                "ppm",
                "scatter_err",
                "drop",
                "score",
            ]
        ],
        flush=True,
    )
    return row


if __name__ == "__main__":
    sets = {g: segments(g) for g in ["spoc", "qlp"]}
    out = []
    for col in (0, 1):
        trials = {k: arrays(v, col) for k, v in sets.items()}
        both = arrays(sets["spoc"] + sets["qlp"], col)
        fits = {k: best(f) for k, f in trials.items()}
        for g, c in trials.items():
            out.append(report(c, [0.0, 0.0, d * 24], g, col, "initial"))
            for k, q in fits.items():
                out.append(report(c, q, g, col, k))
        out.append(report(both, best(both), "pooled", col, "pooled"))
    write("fits6257.csv", out)
