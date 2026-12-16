"""Check the fixed CM Dra path in the 20 s fast cadence light curves."""

from cmshape import array, statekeys, losses, source, write, np, residual, loss
from cmvalidate import predict
from cmwindow import ep, pb
from emberscan import retrieve
from scipy.stats import median_abs_deviation as mad
from scipy.optimize import minimize_scalar


def compare(t, y, model, peak):
    x = (t - peak) * 1440
    s = mad(np.diff(y), scale="normal") / np.sqrt(2)
    bins = np.zeros(len(x), int)

    def score(m):
        return loss(residual(x / 80, y + m, s, bins)).sum()

    base = score(0.0)
    g = base - score(model)
    f = minimize_scalar(lambda a: score(a * model), bounds=(-2, 3), method="bounded")
    off = (model < 1) & (abs(x) > 41)
    assert off.sum() >= 40
    core = model > 800
    a = np.column_stack([np.ones(len(x)), x / 80])
    good = off.copy()
    for _ in range(4):
        z = y - a @ np.linalg.lstsq(a[good], y[good], rcond=None)[0]
        good = off & (abs(z) < 4.5 * s)
    assert core.sum() > 42
    return dict(
        n=len(t),
        inside=core.sum(),
        left=sum(good & (x < 0)),
        right=sum(good & (x > 0)),
        sig=s,
        model=model[core].mean(),
        depth=-z[core].mean(),
        gain=g,
        factor=f.x,
        free=base - f.fun,
        spikes=sum(z > 5 * s),
        maxrise=z.max(),
    ), z


def run():
    row = source("cmshape.csv")[0]
    assert row["key"] == "sap" and row["way"] == "1"
    visits = {
        int(v["sector"]): int(v["cycle"])
        for v in source("cmwindow.csv")
        if int(v["sector"]) >= 52
    }
    visits[56] = 19
    files = {
        int(v["sector"]): v["name"].replace("-s_lc", "-a_fast-lc")
        for v in source("cmdra_files.csv")
    }
    out = []
    trace = []
    for s, n in sorted(visits.items()):
        t, y, meta, sha = retrieve(files[s])
        y = 1e6 * (y / np.median(y, axis=0) - 1.0)
        ok = abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047
        events = list(predict(row, n))
        assert len(events) == 2
        for b in events:
            peak = b["peak"]
            sel = ok & (abs(t - peak) < 130 / 1440)
            a = t[sel]
            u = a[:, None] + np.arange(-1, 2) / 12960
            m = (
                losses(u.ravel(), array(row, statekeys), float(row["earth"]))
                .sum(0)
                .reshape(u.shape)
                .mean(1)
            )
            for k, key in enumerate(["sap", "pdc"]):
                r, z = compare(a, y[sel, k], m, peak)
                out.append(
                    dict(
                        sector=s,
                        star=b["star"],
                        cycle=n,
                        key=key,
                        peak=peak,
                        name=files[s],
                        sha=sha,
                        **r,
                    )
                )
                if k == 0:
                    print(
                        s,
                        b["star"],
                        *(
                            round(r[j], 2)
                            for j in ["gain", "factor", "depth", "spikes", "maxrise"]
                        ),
                        flush=True,
                    )
                    for j in np.unique(np.floor((a - peak) * 720)):
                        use = np.floor((a - peak) * 720) == j
                        trace.append(
                            dict(
                                sector=s,
                                star=b["star"],
                                dt=1440 * (a[use].mean() - peak),
                                count=sum(use),
                                measured=z[use].mean(),
                                model=-m[use].mean(),
                            )
                        )
    assert len(out) == 52
    write("cmfast.csv", out)
    write("cmfast_points.csv", trace)


if __name__ == "__main__":
    run()
