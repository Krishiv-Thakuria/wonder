"""Test whether displaced events can be joined by one eccentric eclipse sequence."""

from westcheck import trials, np, Path
from motion import loadfile, measure, summary, glob
from follow import shape
from scipy.optimize import least_squares


def blocks(data):
    out = []
    for s, a in data:
        t = a[:, 0]
        for label, (p, e) in enumerate(trials[:2]):
            for n in np.unique(np.rint((t - e) / p)):
                dt = t - e - n * p
                ok = abs(dt) < 0.55
                x = dt[ok]
                if min(sum(x < -0.19), sum(x > 0.19), sum(abs(x) < 0.085)) < 40:
                    continue
                y = a[ok][:, [2, 3, 4]]
                u, v = a[ok, 5:7].T
                X = np.column_stack((np.ones(len(x)), x, x * x, u, v))
                baseline = abs(x) > 0.18
                trend = X @ np.linalg.lstsq(X[baseline], y[baseline], rcond=None)[0]
                r = y - trend
                scale = np.median(abs(r[baseline]), axis=0) * 1.4826
                good = (abs(r) < 7 * scale).all(1)
                out.append((n, label, x[good], r[good], scale))
    return out


def model(data):
    windows = blocks(data)

    def cost(x, split=False):
        dp, dt0, dt1, d0, d1, amp0, amp1 = x[:7]
        chunks = []
        for n, j, t, y, s in windows:
            time = (dt0, dt1)[j] + n * (x[-1] if split and j else dp)
            transit = shape(t - time, (d0, d1)[j], 0.27)
            chunks.append((y[:, 0] + (amp0, amp1)[j] * transit) / s[0])
        return np.concatenate(chunks)

    for split in (False, True):
        x0 = [0, 0, 0, 0.225, 0.225, 160, 160] + ([0] if split else [])
        upper = [0.0008, 0.09, 0.09, 0.34, 0.34, 600, 600] + ([0.0008] if split else [])
        lower = [-0.0008, -0.09, -0.09, 0.06, 0.06, 0, 0] + ([-0.0008] if split else [])
        sol = least_squares(
            cost,
            x0,
            args=(split,),
            bounds=(lower, upper),
            loss="soft_l1",
            x_scale="jac",
        )
        p = sol.x.copy()
        p[0] += trials[0][0]
        if split:
            p[-1] += trials[0][0]
        print("separate periods", split, p, "cost", round(sol.cost, 2))


if __name__ == "__main__":
    data = [
        loadfile(f)
        for sub in ["prior/", ""]
        for f in sorted(glob.glob(sub + "*0187463816-*lc.fits"))
    ]
    assert len(data) == 6
    for p, e in trials:
        z = [measure(a, p, e, 0.225) for s, a in data]
        print(p, e, end=" ")
        summary(np.vstack([b for b in z if b.size]))
    model(data)
