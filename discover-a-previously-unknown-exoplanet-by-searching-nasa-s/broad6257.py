"""Search both field groups blindly over the full period grid with an alternate spline baseline."""

from fold6257 import fields, clocks, load, mask, np, Path, write, sys
from direct1438 import BSpline, mad, io, subprocess


def clean(f, g, col):
    sec, t, y, dt = load(f, g)
    good = mask(t, 0)
    t = t[good]
    y = y[good, col]
    return spline(t, y, dt)


def spline(t, y, dt):
    rows = []
    for index in np.split(np.arange(len(t)), np.where(np.diff(t) > 0.55)[0] + 1):
        if len(index) < 45 or np.ptp(t[index]) < 1.5:
            continue
        x = t[index]
        z = y[index]
        spacing = 1.25
        knots = np.r_[
            np.repeat(x.min(), 3),
            np.linspace(x.min(), x.max(), int(np.ceil(np.ptp(x) / spacing)) + 1),
            np.repeat(x.max(), 3),
        ]
        X = BSpline.design_matrix(x, knots, 3).toarray()
        good = np.ones(len(x), bool)
        for j in range(4):
            fit = X @ np.linalg.lstsq(X[good], z[good], rcond=None)[0]
            v = z - fit
            good &= abs(v) < 5 * mad(v[good])
        x, v = x[good], v[good]
        if len(x) < 32:
            continue
        centers = np.rint((x - x[0]) * 48).astype(int)
        n = np.bincount(centers)
        valid = n >= 0.45 / (48 * dt)

        def avg(a):
            return np.bincount(centers, weights=a)[valid] / n[valid]

        rows.append(np.column_stack([avg(x), avg(v), np.ones(sum(valid))]))
    a = np.vstack(rows)
    s = mad(a[:, 1])
    assert s > 0 and np.isfinite(s)
    a[:, 2] = s
    return a


def run(data, name):
    print(name, len(data), flush=True)
    buf = io.StringIO()
    np.savetxt(buf, data, fmt="%.12g")
    z = np.loadtxt(
        io.BytesIO(
            subprocess.check_output(["./direct1438"], input=buf.getvalue().encode())
        )
    )
    out = []
    for sign, j in [(1, 1), (-1, 4)]:
        peaks = []
        order = np.argsort(-z[:, j])
        for i in order:
            per = z[i, 0]
            if any(abs(per / q - 1) < 0.001 for q in peaks):
                continue
            peaks.append(per)
            sc, epoch, dur = z[i, j : j + 3]
            row = dict(
                group=name,
                sign=sign,
                period=per,
                score=sc,
                epoch=epoch,
                width=dur,
                rank=len(peaks),
            )
            out.append(row)
            if len(peaks) <= 2 or abs(per / clocks[0][0] - 1) < 0.001:
                print(name, sign, len(peaks), per, sc, epoch, dur, flush=True)
            if len(peaks) >= 100:
                break
        # Include the best result inside the period neighborhood even if below rank 100.
        near = abs(z[:, 0] / clocks[0][0] - 1) < 0.001
        i = order[np.argmax(near[order])]
        if not any(v["period"] == z[i, 0] and v["sign"] == sign for v in out):
            sc, epoch, dur = z[i, j : j + 3]
            out.append(
                dict(
                    group=name,
                    sign=sign,
                    period=z[i, 0],
                    score=sc,
                    epoch=epoch,
                    width=dur,
                    rank=">100",
                )
            )
            print(name, sign, ">100", z[i, 0], sc, epoch, dur, flush=True)
    write("bls6257_" + name + ".csv", out)


if __name__ == "__main__":
    col = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    kind = ["corr", "raw"][col]
    arr = {}
    for g in ["qlp", "spoc"]:
        a = np.vstack([clean(f, g, col) for f in fields(g)])
        arr[g] = a
        run(a, g + "_" + kind)
    both = np.vstack(list(arr.values()))
    run(both[np.argsort(both[:, 0])], "both_" + kind)
