"""Compare the frozen crossings against no crossings, allowing both one flare per block."""

from cmnoise import (
    np,
    readobs,
    e,
    p,
    curves,
    kernel,
    pb,
    valid,
    blocks,
    timing,
    correlation,
    write,
    source,
)
from scipy.linalg import solve_triangular


def assess(u, y, m, w):
    C = correlation(abs(u[:, None] - u)) @ w[1:] + np.eye(len(u)) * w[0]
    L = np.linalg.cholesky(C)

    def whiten(a):
        return solve_triangular(L, a, lower=True, check_finite=False)

    q = np.linalg.qr(whiten(np.column_stack([np.ones(len(u)), u])))[0]

    def clean(a):
        x = whiten(a)
        return x - q @ (q.T @ x)

    z = clean(np.column_stack([y, y[:, None] + m, y[:, None] - m]))
    before = (z * z).sum(0)
    best = np.zeros_like(before)
    for decay in [6, 15, 30, 60, 120]:
        for rise in [2, 8, 20, 40]:
            if rise > decay:
                continue
            dt = u[:, None] - np.arange(u.min(), u.max(), 3)
            fl = clean(
                np.exp(
                    -np.maximum(dt, 0) / decay - 0.5 * (np.minimum(dt, 0) / rise) ** 2
                )
            )
            improvement = np.maximum(0, fl.T @ z) ** 2 / np.maximum(
                1e-15, (fl * fl).sum(0)[:, None]
            )
            best = np.maximum(best, improvement.max(0))
    for label, chi in [("fixed", before), ("flare", before - best)]:
        yield label, chi[0] - chi[1 : 1 + m.shape[1]], chi[1 + m.shape[1] :] - chi[0]


def run():
    out = []
    for s in [26, 56, 76, 78, 79, 82, 83, 84, 85, 86]:
        t, y = readobs(s)
        y = y[:, 1]
        mid = e + p * round((np.median(t) - e) / p)
        models = list(curves(s, mid))
        w = kernel(s, t, y, mid)[0]
        for shift in range(-23, 24) if s == 26 else [0]:
            x = (t - mid - shift * pb) * 1440
            tmp = []
            for part, (lo, hi) in enumerate(blocks(s)):
                use = (x >= lo * 60) & (x <= hi * 60) & valid(t)
                if sum(use) < 35:
                    break
                u = x[use]
                m = np.column_stack([np.interp(u, timing, h) for name, h in models])
                for label, g, h in assess(u, y[use], m, w):
                    for (name, _), a, b in zip(models, g, h):
                        tmp.append(
                            dict(
                                sector=s,
                                shift=shift,
                                part=part,
                                name=name,
                                method=label,
                                gain=a,
                                injected=b,
                            )
                        )
            else:
                out += tmp
        print(s, len(out), flush=True)
    write("cmflaretrial.csv", out)


if __name__ == "__main__":
    run()
