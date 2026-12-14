"""Local photometry at the frozen TOI-1438 inner signal. Keep b and c out."""

from rv1438 import P, E, np
from tpf1438 import names
from motion import loadfile, measure, summary
from measure import write
from companions import product
from pathlib import Path
from scipy.optimize import least_squares
import sys

known = [(5.1396666, 3641.839847), (9.4280902, 3632.101735)]


def data(mask=0.10):
    for f in sorted(names()):
        f = f.replace("_tp.fits", "_lc.fits")
        product(f)
        s, a = loadfile(f)
        for p, e in known:
            a = a[abs((a[:, 0] - e + p / 2) % p - p / 2) > mask]
        yield s, a


def events(blocks, epoch=E, d=0.07, method=1):
    out = []
    for s, a in blocks:
        v = measure(a, P, epoch, d, method)
        if len(v):
            out.extend(np.column_stack((v, np.full(len(v), s))))
    return np.array(out)


def report(z):
    print(
        len(z),
        sum(z[:, 2] > 0),
        z[:, 1:5].mean(0).round(2),
        (z[:, 1:5].std(0, ddof=1) / np.sqrt(len(z))).round(2),
        flush=True,
    )


def segments(blocks):
    seg = []
    for s, a in blocks:
        t = a[:, 0]
        for n in np.unique(np.rint((t - E) / P)):
            dt = t - E - n * P
            m = abs(dt) < 0.20
            x = dt[m]
            if min(sum(x < -0.08), sum(x > 0.08), sum(abs(x) < 0.023)) < 20:
                continue
            u, v = a[m, 5:7].T
            X = np.column_stack([1 + 0 * x, x, u, v])
            z = a[m, 1:3]
            base = abs(x) > 0.065
            for _ in range(3):
                y = z - X @ np.linalg.lstsq(X[base], z[base], rcond=None)[0]
                sig = 1.4826 * np.median(abs(y[base]), axis=0)
                base &= (abs(y) < 5 * sig).all(1)
            ok = (abs(y) < 5 * sig).all(1)
            seg.append(
                np.column_stack(
                    (x[ok], y[ok], x[ok] * 0 + n, x[ok] * 0 + s, x[ok] * 0 + sig[1])
                )
            )
    return np.vstack(seg)


def model(a, q):
    offset, slope, d, g, amp = q
    x = a[:, 0] - (offset + (a[:, 3] - 400) * slope) / 1440
    return -amp * np.clip((d / 2 - abs(x)) / (d * g), 0, 1)


def fit(a, col=2):
    q = least_squares(
        lambda q: (a[:, col] - model(a, q)) / a[:, 5],
        [0.0, 0.0, 0.07, 0.15, 100.0],
        bounds=([-24, -0.045, 0.018, 0.02, 0], [24, 0.045, 0.13, 0.49, 700]),
        x_scale="jac",
        loss="soft_l1",
    )
    print(
        "fit",
        np.round(q.x, 5),
        "p,e",
        P + q.x[1] / 1440,
        E + (q.x[0] - 400 * q.x[1]) / 1440,
        flush=True,
    )
    return q.x


def main():
    b = list(data())
    assert len(b) == 38
    z = events(b)
    write(
        "event1438.csv",
        [
            dict(cycle=int(n), sector=int(s), raw=r, corrected=c, east=x, north=y)
            for n, r, c, x, y, s in z
        ],
    )
    print("all, even, odd, three time ranges")
    for q in [
        z,
        z[z[:, 0] % 2 == 0],
        z[z[:, 0] % 2 == 1],
        z[z[:, 5] < 27],
        z[(z[:, 5] >= 27) & (z[:, 5] < 70)],
        z[z[:, 5] >= 70],
    ]:
        report(q)
    for label, kw in [
        ("opposite", dict(epoch=E + P / 2)),
        ("short", dict(d=0.05)),
        ("long", dict(d=0.1)),
        ("no pointing", dict(method=0)),
        ("quadratic pointing", dict(method=2)),
    ]:
        print(label, end=" ")
        report(events(b, **kw))
    a = segments(b)
    print(
        "fit columns: center minutes at cycle 400, minutes per orbit, duration days, ingress fraction, ppm"
    )
    fit(a, 1)
    fit(a)
    np.save("segments1438.npy", a)
    for lo, hi in [(14, 27), (40, 61), (73, 87)]:
        held = (a[:, 4] >= lo) & (a[:, 4] < hi)
        q = fit(a[~held])
        y = a[held, 2]
        m = model(a[held], q) / q[-1]
        print("omitted range", lo, hi, "predicted fit ppm", round(y @ m / (m @ m), 1))


if __name__ == "__main__":
    main()
