"""Describe the sector 26 discrepancy with one planet-time offset at fixed speed."""

from cmpace import np, source, write, measure, grid, e, p, series, reference, ep, pb
from scipy.optimize import least_squares


def run():
    row = source("cmshape.csv")[0]
    t, y, exp = series(26)
    c = e - 11 * p
    sep = abs((t - ep + pb / 4) % (pb / 2) - pb / 4)
    x = (t - c) * 24
    dt = np.arange(-120, 121)
    blocks = [(-13, -1.5), (2.5, 11.7)]
    all_data = {}
    for s, n, lr in [
        (24, -13, [(3.4, 11.7)]),
        (25, -12, [(3.4, 11.7)]),
        (26, -11, blocks),
    ]:
        for i, k, w, g in measure(s, n, lr, row, dt, np.ones_like(dt)):
            all_data[s, i, k, w] = g
    out = []
    curves = []
    for k in ["sap", "pdc"]:
        for w in [0, 6]:
            early, later = [all_data[j, 0, k, w] for j in [24, 25]]
            a, b = [all_data[26, i, k, w] for i in range(2)]
            d0 = dt[early.argmax()]
            d1 = dt[later.argmax()]
            guesses = {
                "fixed": 0,
                "trend": 2 * d1 - d0,
                "first": dt[a.argmax()],
                "last": dt[b.argmax()],
                "joint": dt[(a + b).argmax()],
            }
            for what, d in guesses.items():
                j = d + 120
                out.append(
                    dict(
                        key=k,
                        ref=w,
                        basis=what,
                        sec24=d0,
                        sec25=d1,
                        offset=d,
                        first=a[j],
                        last=b[j],
                        total=a[j] + b[j],
                    )
                )
            print(k, w, guesses)
            if k == "sap" and w == 6:
                for j, d in enumerate(dt):
                    curves.append(
                        dict(
                            offset=d,
                            early=early[j],
                            later=later[j],
                            first=a[j],
                            last=b[j],
                        )
                    )
    write("cmoffset.csv", out)
    write("cmoffset_curve.csv", curves)
    pts = []
    for side, (l, h) in enumerate(blocks):
        take = (x >= l) & (x <= h) & (sep > 0.047 + exp / 2880)
        u = t[take]
        v = u[:, None] + np.arange(-1, 2) / 2160
        m = next(grid(row, v, c, 3, np.array([0, 45, 52]), np.ones(3)))
        for w in [0, 6]:
            z = y[take, 1].copy()
            if w:
                z -= reference(t, y, u, w)[:, 1]
            z -= np.median(z)
            # Plot the same baseline for all curves, estimated without any template.
            B = np.column_stack([np.ones(len(z)), (u - u.mean()) * 6])
            q = least_squares(
                lambda f: (z - B @ f) / 1200, np.zeros(2), loss="soft_l1", f_scale=1.8
            )
            val = z - B @ q.x
            for j in range(len(val)):
                pts.append(
                    dict(
                        ref=w,
                        side=side,
                        hour=x[take][j],
                        resid=val[j],
                        original=-m[0, j],
                        joint=-m[1, j],
                        trend=-m[2, j],
                    )
                )
    write("cmoffset_points.csv", pts)


if __name__ == "__main__":
    run()
