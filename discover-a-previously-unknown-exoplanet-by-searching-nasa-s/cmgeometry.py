"""Check the apparent sky motion required by separate fits to pairs of dips."""

from cmwindow import np, source, write, ab, ep, pb, pi, e, p, rad, ap
from cmclean import ratio, re
from scipy.optimize import least_squares
from astropy.constants import R_sun, au

binary_e = 0.0038
omega = np.deg2rad(119)
inc = np.deg2rad(89.96)
E0 = 2 * np.arctan(
    np.sqrt((1 - binary_e) / (1 + binary_e)) * np.tan(0.5 * (np.pi / 2 - omega))
)
M0 = E0 - binary_e * np.sin(E0)


def pair(t):
    M = 2 * pi * (t - ep) / pb + M0
    E = M
    for i in range(5):
        E = M + binary_e * np.sin(E)
    a = np.cos(E) - binary_e
    b = np.sqrt(1 - binary_e * binary_e) * np.sin(E)
    x = -np.cos(omega) * a + np.sin(omega) * b
    z = np.sin(omega) * a + np.cos(omega) * b
    return x, z


def sx(t, k):
    return pair(t)[0] * ab * (2 * k - 1) * ratio[k]


def roots(way, t, k, n, period=p, epoch=e):
    r = ab * (period / pb) ** (2 / 3)
    center = n * period + epoch
    freq = 2 * pi / period

    def dist(v):
        return way * r * np.sin(freq * (v - center)) - sx(v, k)

    u = t.copy()
    for _ in range(7):
        speed = (dist(u + 1.0e-5) - dist(u - 1.0e-5)) / 2.0e-5
        u -= dist(u) / speed
    assert np.max(abs(dist(u))) < 1.0e-5
    return u, speed


def measure(key):
    table = [r for r in source("cmtimes.csv") if r["key"] == key]

    def col(x):
        return np.array([float(r[x]) for r in table])

    t = col("obs")
    n = col("cycle").astype(int)
    sec = col("sector").astype(int)
    dur = col("minutes")
    tag = col("star").astype(int) - 1
    assert (tag.reshape(-1, 2) == [0, 1]).all()
    assert (sec[1::2] == sec[::2]).all()
    fit = []
    records = []

    # Contrast a fixed separation and drift model with the binary model.
    # Both learn from the fitted times. This is not a reserved experiment.
    def linear(separate):
        j = (t > e + n * p).astype(float)
        design = np.column_stack([1 - j, j, n])
        if separate:
            design = np.column_stack([design, j * n])
        r = least_squares(
            lambda a: (t - e - n * p) * 1440 - design @ a,
            [-250, 250, 0, 0][: design.shape[1]],
            loss="soft_l1",
            f_scale=10,
        )
        return e + n * p + (design @ r.x) / 1440, r

    for name, split in [("fixed_gap", False), ("two_clocks", True)]:
        pred, q = linear(split)
        fit.append(
            dict(
                key=key,
                model=name,
                parameters=len(q.x),
                period=p + q.x[2] / 1440,
                second=p + (q.x[2] + (q.x[3] if split else 0)) / 1440,
                epoch=e + q.x[0] / 1440,
                second_epoch=e + q.x[1] / 1440,
                mae=np.median(abs(t - pred)) * 1440,
                rms=np.sqrt(np.mean((t - pred) ** 2)) * 1440,
            )
        )
    for way in [-1, 1]:
        k = tag if way < 0 else 1 - tag
        x = sx(t, k)
        speed = way * ap * 2 * pi / p
        v = (x[1::2] - x[::2]) / (t[1::2] - t[::2])
        secant = np.sin(pi * (t[1::2] - t[::2]) / p) / (pi * (t[1::2] - t[::2]) / p)
        central = t - n * p - e - p / (2 * pi) * np.arcsin(x / (way * ap))

        def residual(a):
            u = e + a[0] / 1440
            w = p + a[1] / 1440
            return (t - roots(way, t, k, n, w, u)[0]) * 1440

        sol = least_squares(residual, [0, 0], loss="soft_l1", f_scale=6)
        u = e + sol.x[0] / 1440
        w = p + sol.x[1] / 1440
        pred, vel = roots(way, t, k, n, w, u)
        model = 2 * rad[k] / abs(vel) * 1440
        fit.append(
            dict(
                key=key,
                model="forward" if way > 0 else "reverse",
                parameters=2,
                period=w,
                second=w,
                epoch=u,
                second_epoch=u,
                mae=np.median(abs(t - pred)) * 1440,
                rms=np.sqrt(np.mean((t - pred) ** 2)) * 1440,
            )
        )
        for j in range(len(v)):
            ix = np.arange(j * 2, j * 2 + 2)
            a1, a2 = ix[t[ix].argsort()]
            records.append(
                dict(
                    key=key,
                    way=way,
                    sector=sec[a1],
                    cycle=n[a1],
                    first_star=k[a1] + 1,
                    sep_min=(t[a2] - t[a1]) * 1440,
                    ratio=v[j] / (speed * secant[j]),
                    tau1=central[a1] * 1440,
                    tau2=central[a2] * 1440,
                    err1=(t[a1] - pred[a1]) * 1440,
                    err2=(t[a2] - pred[a2]) * 1440,
                    width1=dur[a1],
                    width2=dur[a2],
                    chord1=model[a1],
                    chord2=model[a2],
                    fraction1=dur[a1] / model[a1],
                    fraction2=dur[a2] / model[a2],
                )
            )
        print(
            key,
            way,
            "v",
            np.percentile(v / (speed * secant), [10, 50, 90]),
            "duration",
            np.percentile(dur / model, [10, 50, 90]),
        )
    return fit, records


def run():
    a, b = measure("sap")
    c, d = measure("pdc")
    write("cmgeometry.csv", a + c)
    write("cmpairs.csv", b + d)
    for r in a + c:
        print(
            r["key"],
            r["model"],
            round(r["period"], 7),
            round(r["epoch"], 6),
            round(r["mae"], 1),
            round(r["rms"], 1),
        )
    dist = ap * R_sun.value / au.value
    print("geometry", dist, ap * R_sun.value * 2 * pi / p / 86400000, "km/s")


if __name__ == "__main__":
    run()
