"""Predict CM Dra depth errors from the same measurements of other stars.

Training uses other times in each sector, outside all crossing neighborhoods.
"""

from cmcontrol import samples, visits, source, np, ep, pb, profile, write, mad, extract
from cmwindow import p, e


def contrasts(t, y, center, grid, margin=130.0):
    # Evaluate the same loss contrast at many alternative centers. Local
    # linear reference fitted separately for each aperture with missing data.
    m = len(center)
    j = np.searchsorted(t, center)
    ix = (j[:, None] + np.arange(-67, 67)).clip(0, len(t) - 1)
    dt = (t[ix] - center[:, None]) * 1440
    edge = (ix == 0) | (ix == len(t) - 1)
    u = (t[ix] - ep + pb / 4) % (pb / 2) - pb / 4
    use = (abs(dt) < margin) & (abs(u) > 0.047) & (~edge)
    z = np.interp(dt, grid[0], grid[1])
    core = use & (z > 800)
    side = use & (abs(dt) > 41) & (z < 1)
    eligible = (core.sum(1) >= 12) & (side.sum(1) >= 24)
    mat = []
    for series in y:
        f = series[ix]
        off = side & np.isfinite(f)
        on = core & np.isfinite(f)
        good = (off.sum(1) >= 24) & (on.sum(1) >= 12)
        # Fit clipping cut on each comparison star's successive differences.
        noise = mad(np.diff(series), scale="normal", nan_policy="omit") / np.sqrt(2)
        f = np.nan_to_num(f)
        x = dt / 80
        q = off.copy()
        for i in range(3):
            n = q.sum(1)
            a = (q * x).sum(1)
            b = (q * x * x).sum(1)
            c = (q * f).sum(1)
            d = (q * x * f).sum(1)
            delta = np.maximum(1.0e-9, n * b - a * a)
            r = (
                f
                - ((b * c - a * d) / delta)[:, None]
                - x * ((n * d - a * c) / delta)[:, None]
            )
            q = off & (abs(r) < 5 * noise)
        good &= q.sum(1) >= 18
        v = -(on * r).sum(1) / np.maximum(on.sum(1), 1)
        mat.append(np.where(good, v, np.nan))
    return np.column_stack(mat), eligible


def train(data):
    ok = np.isfinite(data[:, 0])
    a = data[ok]
    mu = np.nanmedian(a, axis=0)
    s = mad(a, scale="normal", axis=0, nan_policy="omit")
    assert np.isfinite(mu + s).all() and min(s) > 0
    z = np.nan_to_num((a - mu) / s)
    x = z[:, 1:].clip(-5, 5)
    y = z[:, 0]
    w = np.ones(len(y))
    for it in range(5):
        # Ridge equivalent to adding 0.25 to each predictor variance.
        b = np.linalg.solve(
            (x.T * w) @ x + np.eye(x.shape[1]) * 0.25 * w.sum(), (x.T * w) @ y
        )
        w = np.minimum(1, 2.0 / np.maximum(0.1, abs(y - x @ b)))

    def predict(d):
        q = np.nan_to_num((d[:, 1:] - mu[1:]) / s[1:]).clip(-5, 5)
        return q @ b * s[0]

    return predict, b * s[0] / s[1:]


def run():
    data = source("cmcontrolfiles.csv")
    events = source("cmcontrol.csv")
    orbit = source("cmshape.csv")[0]
    table = []
    weights = []
    for sec in visits():
        t, names, y = samples(sec, [v for v in data if int(v["sector"]) == sec])
        hits = sorted(set(float(v["peak"]) for v in events if int(v["sector"]) == sec))
        assert len(hits) == 2
        # Ten-minute steps, excluding the day on either side of this visit.
        trial = np.arange(t[0] + 0.1, t[-1] - 0.1, 10 / 1440)
        sample = trial[abs(trial - np.mean(hits)) > 1.0]
        for event in events:
            if int(event["sector"]) != sec:
                continue
            j = ["pdc", "sap"].index(event["column"])
            u = float(event["peak"])
            dt = np.arange(-131.0, 131.01, 0.05)
            grid = (dt, profile(u + dt / 1440, 2.0, orbit))
            A, ok = contrasts(t, y[:, :, j], np.r_[u, sample], grid)
            assert ok[0] and np.isfinite(A[0]).all()
            keep = ok[1:] & np.isfinite(A[1:, 0])
            fit = sample[keep]
            vals = A[1:][keep]
            assert len(fit) > 50
            cfg = dict(sector=sec, star=event["star"], column=event["column"], peak=u)
            # Out-of-sample error on other days. Exclude points within 0.20
            # days of a fold boundary from training to prevent window overlap.
            phase = (fit - t[0]) % 4
            estimate = np.full(len(vals), np.nan)
            for flag in (False, True):
                test = (phase < 2) == flag
                use = (~test) & (phase % 2 > 0.2) & (phase % 2 < 1.8)
                pred, _ = train(vals[use])
                estimate[test] = pred(vals[test])
            pre = mad(vals[:, 0], scale="normal")
            post = mad(vals[:, 0] - estimate, scale="normal")
            pred, b = train(vals)
            common = pred(A[:1])[0]
            table.append(
                dict(
                    **cfg,
                    n=len(fit),
                    raw=A[0, 0],
                    shared=common,
                    corrected=A[0, 0] - common,
                    control_noise=pre,
                    remaining_noise=post,
                )
            )
            for name, x, y0 in zip(names[1:], b, A[0, 1:]):
                weights.append(dict(**cfg, tic=name, slope=x, depth=y0))
        print(sec, len(names), flush=True)
    write("cmcommon.csv", table)
    write("cmcommonslopes.csv", weights)


def review():
    a = source("cmcommon.csv")
    for col in ("sap", "pdc"):
        v = [r for r in a if r["column"] == col]
        assert len(v) == 28
        x, y, z, s, t = np.array(
            [
                [float(r[k]) for r in v]
                for k in (
                    "raw",
                    "shared",
                    "corrected",
                    "control_noise",
                    "remaining_noise",
                )
            ]
        )
        print(
            col,
            sum(z > 0),
            np.round([np.median(c) for c in [x, y, z, s, t]]),
            sum(t < s),
        )
        for r in v:
            if r["sector"] in ("56", "79", "86"):
                print(
                    r["sector"],
                    r["star"],
                    *[round(float(r[k])) for k in ("raw", "shared", "corrected")],
                )


if __name__ == "__main__":
    import sys

    if "--review" not in sys.argv:
        run()
    review()
