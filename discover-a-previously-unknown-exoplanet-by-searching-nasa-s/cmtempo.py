"""Test whether the predicted wider member of each pair also fits light curves better."""

from cmwindow import source, write, mad
from cmwindow import e, p, ep, pb, load, np
from cmdra import collect, cache
from scipy.stats import spearmanr
import sys

sectors = {
    16: -20,
    52: 15,
    56: 19,
    57: 20,
    58: 21,
    59: 22,
    76: 38,
    78: 40,
    79: 41,
    82: 44,
    83: 45,
    84: 46,
    85: 47,
    86: 48,
}


def models(s):
    orig = source("cmshape.csv")[0]
    yield "original", orig
    omit = [
        r for r in source("cmomit.csv") if r["key"] == "sap" and r["omit"] == str(s)
    ]
    assert len(omit) == 1 or s == 56
    yield "short_omit", omit[0] if omit else orig
    for r in source("cmquiet_sap6.csv"):
        if r["omit"] == str(s):
            yield r["group"] + "_omit", r


def predict(s):
    from cmshape import losses, statekeys, array, trajectory, pair, ab, ratio

    n = sectors[s]
    t = e + n * p + np.arange(-9600, 9601) / 14400
    for name, r in models(s):
        v = array(r, statekeys)
        a = losses(t, v, float(r["earth"]), h=0.025)
        group = []
        for j, z in enumerate(a):
            i = np.where(z >= 0.5 * z.max())[0]
            assert z.max() > 300 and np.all(np.diff(i) == 1), (s, name, j, z.max())
            width = len(i) * 0.1
            center = (t[i[0]] + t[i[-1]]) * 0.5
            ts = center + np.array([-1.0, 0.0, 1.0]) / 1440
            proj = pair(ts)[0] * [-ratio[0], ratio[1]][j]
            km = 695700 * ab / 120
            vs = (proj[2] - proj[0]) * km
            obj = trajectory(ts, v, 0.025)[:, 0]
            vp = (obj[2] - obj[0]) * km
            group.append(
                (
                    dict(
                        sector=s,
                        cycle=n,
                        model=name,
                        star=j + 1,
                        center=center,
                        minutes=width,
                        depth=z.max(),
                        vstar=vs,
                        vplanet=vp,
                        speed=abs(vs - vp),
                    ),
                    (t - center) * 1440,
                    z,
                )
            )
        yield group


def improvement(x, y, z):
    from cmshape import loss

    # Each trial receives a robust independent local straight line.
    X = x / 80
    sig = mad(np.diff(y), scale="normal") / np.sqrt(2)
    assert sig > 1
    V = y + np.vstack([np.zeros(len(x)), z])
    W = np.ones_like(V)
    for _ in range(4):
        a = W.sum(1)
        b = W @ X
        c = W @ (X * X)
        d = (W * V).sum(1)
        f = (W * V) @ X
        level = (d * c - b * f) / (a * c - b * b)
        slope = (f * a - b * d) / (a * c - b * b)
        err = (V - level[:, None] - slope[:, None] * X) / sig
        W = 1 / np.sqrt(1 + (err / 1.8) ** 2)
    value = loss(err).sum(1)
    return value[0] - value[1:]


def measure():
    cache.mkdir(exist_ok=True)
    out = []
    for s in sectors:
        f = next(r["name"] for r in source("cmdra_files.csv") if int(r["sector"]) == s)
        collect(f)
        t, y = load(f)
        ok = abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047
        for group in predict(s):
            for j, (r, u, z) in enumerate(group):
                delta = (t - r["center"]) * 1440
                sel = ok & (abs(delta) < 120)
                x = delta[sel]
                widths = np.r_[
                    r["minutes"], group[1 - j][0]["minutes"], np.arange(20, 111, 1.0)
                ]
                xsub = x[:, None] + np.arange(-2, 3) * 0.4
                model = np.interp(
                    xsub[None, :, :] * r["minutes"] / widths[:, None, None],
                    u,
                    z,
                    left=0,
                    right=0,
                ).mean(2)
                for k, key in enumerate(("pdc", "sap")):
                    b = improvement(x, y[sel, k], model)
                    out.append(
                        dict(
                            **r,
                            key=key,
                            n=len(x),
                            pred=b[0],
                            swap=b[1],
                            constant=b[2 + 30],
                            best=int(widths[2 + np.argmax(b[2:])]),
                            winning=max(b[2:]),
                        )
                    )
        print(s, len(out), flush=True)
    write("cmtempo.csv", out)


def summary():
    rows = source("cmtempo.csv")
    results = []
    for key in ("sap", "pdc"):
        for name in (
            "original",
            "short_omit",
            "plane_omit",
            "tilt_omit",
            "radial_omit",
        ):
            r = [v for v in rows if v["key"] == key and v["model"] == name]
            a = lambda k: np.array([float(v[k]) for v in r]).reshape(-1, 2)
            assert len(r) == 28 and np.all(a("star") == np.array([1, 2]))
            delta = (a("pred") - a("swap")).sum(1)
            simulate = np.array([0.0])
            for x in delta:
                simulate = np.r_[simulate + x, simulate - x]
            frac = np.mean(simulate >= sum(delta) - 1e-8)
            order = (a("best")[:, 0] - a("best")[:, 1]) * (
                a("minutes")[:, 0] - a("minutes")[:, 1]
            )
            u = dict(
                key=key,
                model=name,
                wins=(delta > 0).sum(),
                pred=a("pred").sum(),
                swap=a("swap").sum(),
                constant=a("constant").sum(),
                advantage=sum(delta),
                without=min(sum(delta) - delta),
                fraction=frac,
                ordered=(order > 0).sum(),
                rho=spearmanr(a("minutes").ravel(), a("best").ravel()).statistic,
            )
            results.append(u)
            print(
                key,
                name,
                *np.round(
                    [
                        u[k]
                        for k in (
                            "wins",
                            "pred",
                            "swap",
                            "constant",
                            "without",
                            "fraction",
                            "ordered",
                            "rho",
                        )
                    ],
                    4,
                ),
            )
    write("cmtemposcore.csv", results)


if __name__ == "__main__":
    if "--full" in sys.argv:
        measure()
    summary()
