"""Does the changing transverse stellar velocity predict the measured dip lengths?"""

import cmjoint as j
from cmrace import sets
from cmshape import array, initial, np, losses, loss, residual, write, e, p
from scipy.special import logsumexp
from itertools import permutations, product

test = sets["test"]
wanted = test + sets["reserve"] + sets["extra"]
shifts = np.arange(-24, 25, 1.0)
names = ("fixed", "flex")
grid = np.arange(24.0, 92.1, 2.0)


def predictions(a):
    # Always use one earlier model. No prediction comes from refitting here.
    q = array(
        next(r for r in j.source("cmrace_sap6.csv") if r["model"] == "forward"),
        [f"x{i}" for i in range(7)],
    )
    vec = initial(1, q[:6], 0.075)
    offsets = np.arange(-120, 120.01, 0.05)
    out = {}
    for s in wanted:
        t = a[a[:, 4] == s, 0]
        mid = e + round((np.median(t) - e) / p) * p
        approx = mid + np.arange(-660.0, 661.0) / 1440
        rough = losses(approx, vec, q[6])
        for k in [0, 1]:
            ref = approx[np.argmax(rough[k])]
            z = losses(ref + offsets / 1440, vec, q[6])[k]
            peak = z.max()
            i = np.flatnonzero(z > peak / 2)
            assert len(i) > 600 and np.all(np.diff(i) == 1)
            center = offsets[i].mean()
            width = len(i) * 0.05
            out[s, k] = ref + center / 1440, width, offsets - center, z
    return out


def profile(t, y, sigma):
    # Vectorized version of cmshape.residual, with one local line per fit.
    w = np.ones_like(y)
    u = t / 60.0

    def total(x):
        return np.sum(x, axis=-1, keepdims=True)

    for i in range(4):
        c, d, h, v, z = [total(x) for x in [w, w * u, w * u * u, w * y, w * u * y]]
        b = (v * h - z * d) / (c * h - d * d)
        m = (c * z - d * v) / (c * h - d * d)
        r = (y - b - m * u) / sigma
        w = 1 / np.sqrt(1 + (r / 1.8) ** 2)
    return loss(r).sum(-1)


def scores(a, pred, options):
    store = []
    for (s, k), (tc, w, u, z) in pred.items():
        block = a[(a[:, 4] == s) & (abs(a[:, 0] - tc) < 100 / 1440)]
        dt = (block[:, 0] - tc) * 1440
        y = block[:, 2]
        sigma = block[0, 3]
        base = profile(dt, y, sigma)
        check = loss(residual(dt / 60.0, y, sigma, np.zeros(len(dt), int))).sum()
        np.testing.assert_allclose(base, check)
        diff = dt[None, None, :] - shifts[None, :, None]
        # Stretch only in time, before integrating over each two-minute sample.
        scale = (w / options)[:, None, None]
        model = np.zeros((len(options), len(shifts), len(dt)))
        for sub in np.arange(-3, 4) * 2.0 / 7:
            model += np.interp((diff + sub) * scale, u, z, left=0.0, right=0.0) / 7
        gain = base - profile(dt, y + model, sigma)
        logprior = -0.5 * (shifts / 8.0) ** 2
        fixed = gain[:, len(shifts) // 2]
        flex = 2 * (logsumexp(gain / 2 + logprior, axis=1) - logsumexp(logprior))
        store.append((s, k, tc, w, len(y), min(dt), max(dt), fixed, flex))
    return store


def compare(a, key, ref, pred, options):
    store = scores(a, pred, options)
    details = []
    summary = []
    take = [(s, k) for s in test for k in [0, 1]]
    n = len(test)
    y0 = np.array([pred[i][1] for i in take]).reshape(n, 2)
    per = np.array(list(permutations(range(n))))
    swaps = np.array(list(product([0, 1], repeat=n)))
    rng = np.random.default_rng(4177)
    random = np.argsort(rng.random((65536, n * 2)), axis=1)
    for method in names:
        scores0 = np.array([x[-2 if method == "fixed" else -1] for x in store])
        for i, (s, k, tc, w, count, lo, hi, _, _) in enumerate(store):
            v = scores0[i]
            best = grid[np.argmax(v[: len(grid)])]
            details.append(
                dict(
                    channel=key,
                    reference=ref,
                    method=method,
                    sector=s,
                    star=k + 1,
                    tc=tc,
                    predicted=w,
                    n=count,
                    lo=lo,
                    hi=hi,
                    peak_grid=best,
                    score=v[len(grid) + i],
                    best=v[: len(grid)].max(),
                    common=v[-1],
                )
            )
        x = scores0[: 2 * n]
        mat = x[:, len(grid) : len(grid) + n * 2]
        selected = np.diag(mat)
        real = selected.sum()
        others = mat[np.arange(2 * n), random].sum(1)
        byyear = mat[
            np.arange(n * 2),
            (per[:, :, None] * 2 + np.arange(2)).reshape(len(per), 2 * n),
        ].sum(1)
        flips = mat[
            np.arange(n * 2),
            (
                (np.arange(n) * 2)[None, :, None] + (swaps[:, :, None] ^ np.arange(2))
            ).reshape(len(swaps), 2 * n),
        ].sum(1)
        common = x[:, : len(grid)].sum(0)
        each = x[:, : len(grid)].reshape(n, 2, -1).sum(0)
        adv = (selected - x[:, -1]).reshape(n, 2)
        best = grid[x[:, : len(grid)].argmax(1)]
        row = dict(
            channel=key,
            reference=ref,
            method=method,
            assigned=real,
            median_length=options[-1],
            median_gain=x[:, -1].sum(),
            opt_length=grid[common.argmax()],
            opt_gain=common.max(),
            first=grid[each[0].argmax()],
            second=grid[each[1].argmax()],
            separate=each.max(1).sum(),
            agree=(adv > 0).sum(),
            omit_min=adv.sum() - adv.sum(1).max(),
            corr=np.corrcoef(best, y0.ravel())[0, 1],
            arbitrary=(others >= real - 1e-7).sum(),
            visit=(byyear >= real - 1e-7).sum(),
            swap=(flips >= real - 1e-7).sum(),
            swapgain=real - flips[-1],
        )
        summary.append(row)
        print(
            key,
            ref,
            method,
            np.round(
                [
                    real,
                    real - common.max(),
                    real - row["separate"],
                    row["corr"],
                    row["swapgain"],
                ],
                2,
            ),
            row["visit"],
            row["swap"],
            row["arbitrary"],
            flush=True,
        )
    return summary, details


def run():
    a = j.data("sap", 6)
    pred = predictions(a)
    w = [v[1] for v in pred.values()]
    options = np.r_[grid, w, np.median(w[: 2 * len(test)])]
    rows = []
    parts = []
    for key, ref in [("sap", 6), ("sap", 0), ("pdc", 6), ("pdc", 0)]:
        if key != "sap" or ref != 6:
            a = j.data(key, ref)
        x, y = compare(a, key, ref, pred, options)
        rows += x
        parts += y
    write("cmstretch.csv", rows)
    write("cmstretchparts.csv", parts)


if __name__ == "__main__":
    run()
