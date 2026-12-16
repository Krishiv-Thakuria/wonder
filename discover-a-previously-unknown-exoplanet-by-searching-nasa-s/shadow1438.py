"""Forward-model the contaminating eclipse at actual times of Palomar observations.
Compare against TESS fold by sector, then propagate both bootstraps. Fixed clock.
"""

import sys
import numpy as np
from beatlist import Path, read, write
from rv1438 import P, E
from model6257 import occult

base = Path(__file__).resolve().parent
fit = read(base / "physical1438.csv")[0]
p, e = (float(fit[s]) for s in ["period", "btjd400"])
minute = np.arange(201) / 2


def fold():
    # Combine +t and -t after centering, only evaluating symmetric models.
    t, r, y, n, s, err = np.load("segments1438.npy").T
    j = np.rint(2880 * abs(t + (E + 400 * P - e) + (n - 400) * (P - p))).astype(int)
    out = []
    for sec in np.unique(s):
        u = (s == sec) & (j < len(minute))
        w = err[u] ** -2

        def bin_sum(a):
            return np.bincount(j[u], weights=a, minlength=len(minute))

        for i, (wt, raw, cor) in enumerate(
            zip(bin_sum(w), bin_sum(-r[u] * w), bin_sum(-y[u] * w))
        ):
            if wt:
                out.append(dict(sector=int(sec), bin=i, weight=wt, raw=raw, corr=cor))
    write("shadowfold.csv", out)


def observations():
    a = read(
        Path("shadowfold.csv") if "--fold" in sys.argv else base / "shadowfold.csv"
    )
    sec, inv = np.unique([int(r["sector"]) for r in a], return_inverse=True)
    c = np.zeros((3, len(sec), len(minute)))
    c[:, inv, [int(r["bin"]) for r in a]] = np.array(
        [[float(r[f]) for f in ["weight", "raw", "corr"]] for r in a]
    ).T
    return sec, c


def times(rows):
    cycles = (np.array([float(z["bjd"]) for z in rows]) - e) / p
    return abs(cycles - np.rint(cycles)) * p * 1440


def ground():
    a = read(base / "ground1438.csv")
    pairs = []
    for t, r in zip(a[::2], a[1::2]):
        assert t["pair"] == r["pair"] and t["filtercode"] == r["filtercode"]
        if (
            t["filtercode"] in ("zi", "zr")
            and max(abs(float(t[k])) for k in ["dt", "old"]) <= 30
        ):
            pairs.append((t, r))
    t, r = zip(*pairs)
    assert len(t) == 20 and min(times(r)) > 120
    return t, r


def ground_sums(t, r, m, sel, rng, reps):
    def col(a, f):
        return np.array([float(v[f]) for v in a])

    w = 1 / (col(t, m + "_err") ** 2 + col(r, m + "_err") ** 2)
    dates, idx = np.unique([v["filefracday"][:8] for v in t], return_inverse=True)
    n = len(dates)
    cnt = np.vstack([np.ones(n), rng.multinomial(n, np.ones(n) / n, size=reps)])[:, idx]
    ww = w * cnt
    if sel != "both":
        ww *= np.array([v["filtercode"] == sel for v in t])
    # Telescopes and depths differ between bands. Calibrate each using its
    # measured mean control flux, rather than calibrating on each noisy pair.
    wwflux = ww.copy()
    for band in ("zr", "zi"):
        k = np.array([v["filtercode"] == band for v in t])
        b = ww[:, k]
        wwflux[:, k] *= ((b @ col(r, m)[k]) / np.maximum(1e-30, b.sum(1)))[:, None]
    return 1 - (ww @ col(t, m)) / (ww @ col(r, m)), wwflux / (ww @ col(r, m))[:, None]


def shapes(t):
    # Interpolate a profile library in fractional time from center to contact.
    xx = np.arange(1001) * 0.001
    params = []
    c = []
    z = []
    for k in [
        0.01,
        0.35,
        0.42,
        0.47,
        0.50,
        0.55,
        0.60,
        0.65,
        0.70,
        0.8,
        0.9,
        1.0,
        1.15,
        1.3,
        1.6,
        2.0,
        2.5,
        3.0,
        4.0,
        6.0,
        8.0,
        10.0,
    ]:
        for u, v in [(0.4, 0.2)] if k == 0.01 else [(0.2, 0.15), (0.5, 0.25)]:
            for b in np.arange(0, 0.951, 0.05) * (1 + k):
                y = occult(np.sqrt(b * b + ((1 + k) ** 2 - b * b) * xx**2), k, u, v)
                if y[0] < 0.06 and k > 0.01:
                    continue
                h = y / y[0]
                d = np.arange(62, 183, 3)
                om = 2 * np.pi / (p * 1440)

                def sample(a, smear):
                    # Equal times about midexposure. Duration is first to fourth contact.
                    sin = np.sin(om * (a[:, None] + smear))
                    x = abs(sin[None, :, :]) / np.sin(om * d[:, None, None] / 2)
                    return np.interp(x, xx, h, right=0).mean(axis=2)

                c.append(sample(minute, np.arange(-0.8, 0.81, 0.4)))
                z.append(sample(t, np.array([-0.167, 0, 0.167])))
                params.extend([[k, b, u, v, dt, y[0]] for dt in d])
    return np.array(params), np.vstack(c), np.vstack(z)


def scores(uv, cap):
    xy, xx = uv
    best = np.minimum(cap[:, None], np.maximum(xy / xx, 0))
    return best, best * (2 * xy - best * xx)


def test():
    z = np.linspace(0, 12, 1201)
    for k in (0.01, 0.6, 1.0, 1.3, 2.0, 6.0, 10.0):
        a = occult(z, k, 0.5, 0.25)
        assert np.allclose(a[z <= k - 1], 1)
        assert np.max(np.diff(a)) < 1.0e-4 and a[-1] == 0 and np.max(a) < 1.00001
        np.testing.assert_allclose(occult(z, k, 0, 0)[0], min(k * k, 1.0), atol=1.0e-7)


def run():
    test()
    if "--fold" in sys.argv:
        fold()
    sec, (w, x, y) = observations()
    t, r = ground()
    pars, g, gz = shapes(times(t))
    print(
        "shape library",
        g.shape,
        "sectors",
        len(sec),
        "minutes",
        np.round(times(t), 1),
        flush=True,
    )
    kk, bb, u, v, d, occ = pars.T
    reps = 1024
    rng = np.random.default_rng(143838)
    cnt = np.vstack(
        [
            np.ones(len(sec)),
            rng.multinomial(len(sec), np.ones(len(sec)) / len(sec), size=reps),
        ]
    )
    methods = ["nominal", "wings", "linear"]
    groundset = {
        (m, b): ground_sums(t, r, m, b, np.random.default_rng(123), reps)
        for m in methods
        for b in ["both", "zr"]
    }
    out = []
    gr = []
    qs = {
        a["method"]: float(a["ratio"])
        for a in read(base / "dr4dilution.csv")
        if a["toi"] == "1438"
    }
    nb = kk > 0.01
    for col, flux in [("corrected", y), ("raw", x)]:
        ys = g @ flux.T
        wt = (g * g) @ w.T
        for name in [
            "host",
            "MIT_smaller",
            "Gaia_RP_proxy",
            "SVO_slope",
            "MIT_slope",
            "TIC",
        ]:
            q = qs.get(name, 1.0) if name != "MIT_smaller" else qs["MIT_slope"]
            cap = (
                np.where(nb, occ * 1e6 * q / (1 + q), 0)
                if name != "host"
                else np.where(nb, 0, 1000)
            )
            if name == "MIT_smaller":
                cap[kk > 1] = 0
            # Memory-bounded bootstrap. Nonnegative free dilution, capped
            # by a fully dark occultor in front of the assumed star.
            ix = []
            peak = []
            gain = []
            for i in range(0, reps + 1, 64):
                c = cnt[i : i + 64].T
                a, z = scores((ys @ c, wt @ c), cap)
                ii = z.argmax(0)
                jj = np.arange(len(ii))
                ix.extend(ii)
                peak.extend(a[ii, jj])
                gain.extend(z[ii, jj])
                if i == 0:
                    for k in np.unique(kk[cap > 0]):
                        inds = np.flatnonzero(kk == k)
                        j = inds[z[inds, 0].argmax()]
                        gr.append(
                            dict(
                                flux=col,
                                source=name,
                                k=k,
                                b=bb[j],
                                u=u[j],
                                v=v[j],
                                minutes=d[j],
                                peak=a[j, 0],
                                gain=z[j, 0],
                            )
                        )
            peak = np.array(peak)
            gain = np.array(gain)
            if name == "host":
                host = gain
            j = ix[0]

            def report(f, k, a):
                f[k] = a[0]
                for suff, v1 in zip(["lo", "hi"], np.percentile(a[1:], [2.5, 97.5])):
                    f[k + "_" + suff] = v1

            row = dict(
                flux=col,
                source=name,
                k=kk[j],
                b=bb[j],
                u=u[j],
                v=v[j],
                minutes=d[j],
                gain=gain[0],
            )
            report(row, "diff", host - gain)
            report(row, "peak", peak)
            print(
                col,
                name,
                np.round([gain[0], row["diff_lo"], row["diff_hi"], peak[0]], 2),
                flush=True,
            )
            if name == "host":
                continue
            for (m, b), (obs, ww) in groundset.items():
                f = dict(**row, psf=m, band=b)
                pred = np.sum(ww * gz[ix], axis=1) * peak * (1 + q) / (q * 1e6)
                report(f, "obs", obs)
                report(f, "expected", pred)
                report(f, "gap", pred - obs)
                report(f, "scale", obs / pred)
                out.append(f)
    write("shadow1438.csv", out)
    write("shadowgrid.csv", gr)


if __name__ == "__main__":
    run()
