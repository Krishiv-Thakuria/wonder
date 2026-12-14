"""Unbinned local depth, shape and pointing diagnostics after masking TOI-1741.01."""

from motion import measure, loadfile, np
from companions import product
from broad_hosts import files, stars
from measure import write
from pathlib import Path
import sys

P, E = 21.01246546119717, 1697.9528841091299


def data():
    line = next(r for r in stars if r.startswith("198206613\t"))
    for f in sorted(sum(files(line), [])):
        product(f)
        s, a = loadfile(f)
        for p, e, h in [
            (10.940838923313398, 1692.377507, 0.12),
            (198.312, 1865.2, 0.36),
        ]:
            a = a[abs((a[:, 0] - e + p / 2) % p - p / 2) > h]
        yield s, a


def test(a, d=0.07, shift=0, method=1):
    z = []
    for s, v in a:
        for row in measure(v, P, E + shift, d, method):
            z.append([s, *row])
    return np.array(z)


def show(y):
    x = y[:, 2:]
    print(
        len(x),
        sum(x[:, 1] > 0),
        np.round(x.mean(0), 2),
        np.round(x.std(0, ddof=1) / np.sqrt(len(x)), 2),
        flush=True,
    )


def segments(a):
    parts = []
    for s, v in a:
        t = v[:, 0]
        for n in np.unique(np.rint((t - E) / P)):
            x = t - E - n * P
            j = abs(x) < 0.38
            dt = x[j]
            if min(sum(dt < -0.16), sum(dt > 0.16), sum(abs(dt) < 0.035)) < 30:
                continue
            X = np.column_stack([1 + 0 * dt, dt, dt**2, v[j, 5:7]])
            base = abs(dt) > 0.11
            y = v[j, 1:3]
            for _ in range(3):
                res = y - X @ np.linalg.lstsq(X[base], y[base], rcond=None)[0]
                sig = 1.4826 * np.median(abs(res[base]), axis=0)
                ok = (abs(res) < 5 * sig).all(1)
                base &= ok
            parts.append(
                np.column_stack(
                    [
                        dt[ok],
                        res[ok],
                        np.full(sum(ok), n),
                        np.full(sum(ok), s),
                        np.full(sum(ok), sig[1]),
                    ]
                )
            )
    return np.vstack(parts)


if __name__ == "__main__":
    a = list(data())
    z = test(a)
    print("primary even odd opposite no-pointing quadratic-pointing")
    for q in [
        z,
        z[z[:, 1] % 2 == 0],
        z[z[:, 1] % 2 == 1],
        test(a, shift=P / 2),
        test(a, method=0),
        test(a, method=2),
    ]:
        show(q)
    for width in [0.04, 0.10, 0.15, 0.20]:
        print(width, end=" ")
        show(test(a, d=width))
    write(
        "event1741.csv",
        [
            dict(sector=int(s), cycle=int(n), raw=raw, corrected=y, east=x, north=v)
            for s, n, raw, y, x, v in z
        ],
    )
    b = segments(a)
    np.save("segments1741.npy", b)
    print("external baseline 30 min bins")
    for j in range(-9, 10):
        c = b[np.rint(b[:, 0] * 48) == j]
        y = np.array([c[c[:, 3] == n, 2].mean() for n in np.unique(c[:, 3])])
        print(j, round(y.mean()), round(y.std() / np.sqrt(len(y))))
