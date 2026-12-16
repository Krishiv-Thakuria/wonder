"""Apply the CM Draconis orbit directly to the corresponding MIT QLP times."""

from cmfull import sectors, raw, np, write
from cmlong import profile, assess, reference, mad
from cmwindow import ep, pb, series, source, p, e


def eclipse(t):
    return (t - ep + 0.25 * pb) % (pb * 0.5) - 0.25 * pb


def template():
    # Empirical stellar eclipse profile from two-minute reductions.
    ts = []
    ys = []
    for s in sectors:
        if s == 15:
            continue
        t, y, exp = series(s)
        k = np.rint((t - ep) * 2 / pb).astype(int) % 2
        phase = eclipse(t)
        use = abs(phase) < 0.060
        ts.append(phase[use] + 0.25 * k[use])
        ys.append(y[use, 0] - np.median(y[~use, 0]))
    u, z = np.concatenate(ts), np.concatenate(ys)
    ix = np.rint(u * 1440).astype(int)
    a = np.unique(ix)
    return a / 1440, np.array([np.median(z[ix == j]) for j in a])


def calibrate(t, y, exp, curve):
    phase = eclipse(t)
    ok = abs(phase) < 0.045
    k = np.rint((t[ok] - ep) * 2 / pb).astype(int) % 2
    offsets = np.linspace(-0.5, 0.5, 102, endpoint=False) + 0.5 / 102
    v = phase[ok, None] + 0.25 * k[:, None] + offsets * exp / 1440.0
    z = np.interp(v, *curve).mean(1)
    depth = np.linalg.lstsq(np.column_stack([np.ones(len(z)), z]), y[ok], rcond=None)[
        0
    ][1]
    return depth


def blocks(s):
    if s in (24, 25, 26):
        if s == 26:
            yield -11, -13, -1.5, "long"
        yield s - 37, 3.4, 11.7, "later"
    elif s == 15:
        yield -21, -8, -1, "early"
        yield -21, 1, 9, "later"
    else:
        for v in source("cmwindow.csv"):
            if int(v["sector"]) != s:
                continue
            n = int(v["cycle"])
            c = (float(v["center"]) - e - n * p) * 24
            yield n, c - 2.25, c + 2.25, "early" if c < 0 else "later"


def run():
    r = next(v for v in source("cmshape.csv") if v["key"] == "sap" and v["way"] == "1")
    curve = template()
    checks = []
    points = []
    for s in sectors:
        t, y, exp, info = raw(s)
        scale = calibrate(t, y, exp, curve)
        assert np.all((scale > 0.35) & (scale < 1.5))
        sep = abs(eclipse(t))
        good = (sep[:-1] > 0.07) & (sep[1:] > 0.07) & (np.diff(t) < 1.05 * exp / 1440)
        noise = mad(np.diff(y, axis=0)[good], axis=0, scale="normal") / np.sqrt(2)
        for n, l, h, tag in blocks(s):
            tt = (t - e - n * p) * 24
            ok = (tt >= l) & (tt <= h) & (sep > 0.047 + exp / 2880)
            if not ok.any():
                print(s, tag, "gap", flush=True)
                continue
            u = t[ok]
            x = tt[ok]
            pred = profile(u, exp, r)
            if len(u) < 6 or pred.max() < 500:
                print(s, tag, "poor", len(u), pred.max(), flush=True)
                continue
            for k in [0, 6]:
                z = reference(t, y, u, k) if k else np.zeros_like(y[ok])
                for i, col in enumerate(["raw", "clean"]):
                    b = y[ok, i] - z[:, i]
                    b -= np.median(b)
                    model = pred * scale[i]
                    result, detrend = assess(x - (l + h) * 0.5, b, model, noise[i], 1)
                    checks.append(
                        dict(
                            sector=s,
                            block=tag,
                            ref_cycles=k,
                            product=col,
                            dilution=scale[i],
                            **result,
                        )
                    )
                    if not i and k == 6:
                        print(
                            s,
                            tag,
                            round(scale[i], 3),
                            len(u),
                            result["above"],
                            round(result["factor"], 2),
                            round(result["gain"], 2),
                            flush=True,
                        )
                        for v, w, d, m in zip(u, x, detrend, model):
                            points.append(
                                dict(
                                    sector=s, block=tag, time=v, hour=w, ppm=d, model=-m
                                )
                            )
    write("cmcompare.csv", checks)
    write("cmcompare_points.csv", points)


if __name__ == "__main__":
    run()
