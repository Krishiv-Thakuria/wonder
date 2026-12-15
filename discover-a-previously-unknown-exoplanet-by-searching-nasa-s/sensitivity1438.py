"""Measure timing information independently of the proposed TOI-1438 dips."""

from tpf1438 import names, product
from motion import loadfile
from pull1438 import p, e, np, write
from pathlib import Path
from scipy.optimize import least_squares
from scipy.stats import median_abs_deviation as mad
import csv, sys

base = Path(__file__).parent


def read(f):
    with open(f) as h:
        return list(csv.DictReader(h))


def photometry():
    for f in sorted(names()):
        file = f.replace("_tp.fits", "_lc.fits")
        product(file)
        yield loadfile(file)


def sample(blocks, i):
    for sec, a in blocks:
        t = a[:, 0]
        keep = np.ones(len(a), bool)
        for j in range(3):
            if j != i:
                keep &= abs((t - e[j] + p[j] / 2) % p[j] - p[j] / 2) > 0.115
        for n in np.unique(np.rint((t - e[i]) / p[i])):
            dt = (t - e[i] - n * p[i]) * 86400
            use = keep & (abs(dt) < 9000)
            x = dt[use]
            y = a[use, 1:3]
            side = abs(x) > 4500
            if min((x < -4500).sum(), (x > 4500).sum(), (abs(x) < 1650).sum()) < 15:
                continue
            if (
                min(((x > 1000) & (x < 3100)).sum(), ((x < -1000) & (x > -3100)).sum())
                < 9
            ):
                continue
            mat = np.column_stack([np.ones(len(x)), x / 9000])
            for _ in range(3):
                y = y - mat @ np.linalg.lstsq(mat[side], y[side], rcond=None)[0]
                scale = np.maximum(100.0, mad(y[side], axis=0, scale="normal"))
                clean = (abs(y) < 6 * scale).all(axis=1)
                side &= clean
            if clean.sum() < 70 or side.sum() < 24:
                continue
            yield int(n), sec, x[clean], y[clean], scale


def model(x, n, q, delta=0):
    amp, width, edge, tc, slope = q
    u = x - tc - n * slope - delta

    def v(d):
        return -amp * np.clip((width / 2 - abs(u + d)) / edge, 0, 1)

    return sum(v(dt) for dt in [-48, -24, 0, 24, 48]) / 5


def measure(blocks, sim, i, col):
    records = list(sample(blocks, i))
    vector = np.vstack(
        [
            np.column_stack([x, x * 0 + n, y[:, col], x * 0 + scale[col]])
            for n, sec, x, y, scale in records
        ]
    )
    x, n, y, scale = vector.T
    fit = least_squares(
        lambda q: (y - model(x, n, q)) / scale,
        [870.0, 3800.0 if i == 1 else 5900.0, 1050.0, 0.0, 0.0],
        bounds=([100, 2500, 260, -440, -1.5], [1900, 8000, 2300, 440, 1.5]),
        x_scale="jac",
        loss="soft_l1",
    )
    q = fit.x
    assert fit.success
    print("body", i, "col", col, len(records), "shape", q.round(3), flush=True)
    body = ["trial", "b", "c"][i]
    dynamics = {int(r["cycle"]): r for r in sim if r["body"] == body}
    rows = []
    for cycle, sec, x, v, s in records:
        prediction = dynamics[cycle]
        base_y = model(x, cycle, q)
        grad = (model(x, cycle, q, 3) - model(x, cycle, q, -3)) / 6
        # Project out each window's intercept, slope and depth. The residual derivative
        # measures sensitivity to shifting transit time, retaining even noisy events.
        design = np.column_stack([np.ones(len(x)), x / 9000, base_y / q[0]])
        grad -= design @ np.linalg.lstsq(design, grad, rcond=None)[0]
        norm = grad @ grad
        if norm < 0.01:
            continue
        offset = grad @ (v[:, col] - base_y) / norm
        err = s[col] / np.sqrt(norm)
        small = float(prediction["response_sec"])
        shifted = model(x, cycle, q, 60 * small)
        gain = grad @ (shifted - base_y) / norm
        rows.append(
            dict(
                body=body,
                cycle=cycle,
                sector=sec,
                source=["raw", "corrected"][col],
                nsample=len(x),
                offset=offset,
                sigma=err,
                known=float(prediction["zero_sec"]),
                inner=small,
                shift=gain,
                depth=q[0],
                duration_sec=q[1],
                edge_sec=q[2],
                tc=q[3],
                slope=q[4],
            )
        )
    return rows


def fit_timing(rows):
    # The known interactions and inner differential signal have distinct fixed waveforms.
    # Marginalize over corrections to linear ephemerides and known interactions.
    v = np.array(
        [
            [
                float(r[c])
                for c in (
                    "cycle",
                    "offset",
                    "sigma",
                    "known",
                    "inner",
                    "shift",
                    "sector",
                )
            ]
            for r in rows
        ]
    )
    n, y, s, outer, inner, gain, sec = v.T
    X = np.column_stack((np.ones(len(n)), n - n.mean(), outer, inner))
    W = X / s[:, None]
    inverse = np.linalg.inv(W.T @ W)

    def calc(z):
        return inverse @ (W.T @ (z / s))

    beta = calc(y)
    res = (y - X @ beta) / s
    u = W * res[:, None]
    # Correlation within a sector, including a small-sample multiplicative correction.
    groups = np.unique(sec)
    sums = np.array([u[sec == g].sum(0) for g in groups])
    cov = (
        inverse
        @ sums.T
        @ sums
        @ inverse
        * len(groups)
        / (len(groups) - 1)
        * (len(y) - 1)
        / (len(y) - 4)
    )
    err = np.sqrt(np.diag(cov))
    j = calc(y + gain) - beta
    return dict(
        body=rows[0]["body"],
        source=rows[0]["source"],
        n=len(rows),
        sectors=len(groups),
        median_error=np.median(s),
        known_fit=beta[2],
        known_se=err[2],
        inner_fit=beta[3],
        inner_se=err[3],
        ideal_se=np.sqrt(inverse[3, 3]),
        gain=j[3],
        inner_rms=np.std(inner),
        amplitude_se=np.std(inner) * err[3],
    )


def summary(rows):
    out = []
    for body in ("b", "c"):
        for src in ("raw", "corrected"):
            r = fit_timing(
                [q for q in rows if q["source"] == src and q["body"] == body]
            )
            out.append(r)
            print(
                *(
                    round(float(s), 3) if k not in ("body", "source") else s
                    for k, s in r.items()
                )
            )
    return out


if __name__ == "__main__":
    if "--offline" in sys.argv:
        summary(read(base / "timing1438.csv"))
    else:
        blocks = list(photometry())
        assert len(blocks) == 38
        sim = read((Path() if "--local" in sys.argv else base) / "pull1438.csv")
        rows = [
            v for i in [1, 2] for col in [0, 1] for v in measure(blocks, sim, i, col)
        ]
        write("timing1438.csv", rows)
        write("sensitivity1438.csv", summary(rows))
