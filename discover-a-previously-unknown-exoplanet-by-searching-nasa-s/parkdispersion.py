"""Keep dates with a simultaneous frequency lever arm and remove a daily plasma delay."""

from legorbit import orth
from parkvisits import np, prediction, project, read, write


def daily(t, s, f, y, g):
    out = []
    day = np.floor(t + 0.5)
    for b in np.unique(day):
        j = day == b
        if f[j].max() / f[j].min() < 1.4:
            continue
        a = np.column_stack([np.ones(sum(j)), (1000 / f[j]) ** 2])
        w = 1 / s[j]
        x = w[:, None] * a
        beta = np.linalg.lstsq(
            x, w[:, None] * np.column_stack((y[j], g[j])), rcond=None
        )[0]
        err = np.sqrt(np.linalg.inv(x.T @ x)[0, 0])
        out.append(
            dict(
                t=np.average(t[j], weights=w * w) - 56000,
                n=sum(j),
                span=np.ptp(t[j]),
                minmhz=min(f[j]),
                maxmhz=max(f[j]),
                delay=beta[0, 0],
                forecast=beta[0, 1],
                plasma=beta[1, 0],
                err=err,
            )
        )
    write("parkdaily.csv", out)


def test():
    t, y, v, s = np.array(
        [
            [float(r[k]) for k in ("t", "delay", "forecast", "err")]
            for r in read("parkdaily.csv")
        ]
    ).T
    p = prediction()
    scale = 1000 * np.hypot(float(p["cos"]), float(p["sin"]))
    out = []
    for part, mask in [
        ("all", np.ones(len(t), bool)),
        ("early", t <= np.median(t)),
        ("late", t > np.median(t)),
    ]:
        z = t[mask]
        h = 2 * np.pi * z / 365.25
        x = (z - z.mean()) / np.ptp(z)
        w = 1 / np.hypot(s[mask], 0.5 * np.median(s[mask]))
        X = np.column_stack(
            [
                np.ones(len(z)),
                x,
                x * x,
                np.cos(h),
                np.sin(h),
                np.cos(2 * h),
                np.sin(2 * h),
            ]
        )
        q = orth(X * w[:, None])
        a = project(w * y[mask], q)
        g = project(w * v[mask], q)
        coef = a @ g / (g @ g)
        err = []
        for dt in [60, 120, 365.25]:
            d, j = np.unique(np.floor(z / dt), return_inverse=True)
            u = np.bincount(j, weights=g * (a - g * coef))
            err.append(
                np.linalg.norm(u) / (g @ g) * scale * np.sqrt(len(d) / (len(d) - 1))
            )
        leave = []
        for k in d:
            m = np.floor(z / dt) != k
            xq = orth(X[m] * w[m, None])
            z1 = project(a[m], xq)
            z2 = project(g[m], xq)
            leave.append(z1 @ z2 / (z2 @ z2) * scale)
        print(part, len(z), np.round([coef * scale, *err, min(leave), max(leave)], 2))
        out.append(
            dict(
                part=part,
                n=len(z),
                amp_ns=coef * scale,
                se60=err[0],
                se120=err[1],
                se365=err[2],
                min_omit=min(leave),
                max_omit=max(leave),
            )
        )
    write("parkdispersion.csv", out)


if __name__ == "__main__":
    test()
