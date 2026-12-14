"""Explore QLP transit times compatible with a circular GJ 3126 velocity fit."""

from carm_search import np, data, trig, fit
from hipqlp import check, glob, fits
from pathlib import Path
from measure import write


def profiles():
    obs = dict(data())["J02015+637"]
    t, y, s = obs[:, :3].T
    s = np.hypot(s, np.median(s[:36]))
    dt = t - t[0]
    for p in np.arange(102.0, 109.0, 0.005):
        X = np.column_stack(
            [np.ones(len(t)), dt / 365, trig(dt, 1 / 24.48962), trig(dt, 1 / p)]
        )
        coef = fit(X, y, s)
        chi2 = sum(((y - X @ coef) / s) ** 2)
        A, B = coef[-2:]
        epoch = t[0] - 2457000 + p * (0.25 + np.arctan2(B, A) / (2 * np.pi))
        yield p, epoch, chi2


def phot():
    segments = []
    for f in sorted(glob.glob("*0374029463*llc.fits")):
        s = int(f.split("_s0")[1].split("-")[0])
        a = fits.getdata(f, 1)
        key = "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX"
        t = a["TIME"]
        y = a[key].astype(float)
        raw = a["SAP_FLUX"].astype(float)
        use = (a["QUALITY"] == 0) & np.isfinite(t + y + raw)
        t, y, raw = t[use], y[use], raw[use]
        if len(t) < 50:
            continue
        y, raw = [1e6 * (v / np.median(v) - 1) for v in (y, raw)]
        x = (t - 439.529113275 + 105.279947936 / 2) % 105.279947936 - 105.279947936 / 2
        print(
            s,
            "nearest days",
            round(min(abs(x)), 4),
            "original",
            check(t, y, 105.279947936, 439.529113275, 0.18).round(1),
        )
        segments.append((s, t, y, raw))
    return segments


def search(segs):
    p, e, z = np.array(list(profiles())).T
    z -= min(z)
    focus = z < 9
    print("best P, scanned range", p[z.argmin()], p[focus].min(), p[focus].max())
    shifts = np.arange(-8.0, 8.0, 0.025)
    pp, offs = np.meshgrid(p[focus], shifts)
    pp = pp.ravel()
    t0 = (e[focus] + shifts[:, None]).ravel()
    out = []
    for d in [0.11, 0.18, 0.25]:
        scores = []
        for sec, t, y, raw in segs:
            center = t0 + np.rint((np.mean(t) - t0) / pp) * pp

            def depth(c):
                def mean(a, b):
                    i, j = np.searchsorted(t, [c + a * d, c + b * d])
                    return (sums[j] - sums[i]) / np.maximum(j - i, 1), j - i

                x, k = mean(-0.5, 0.5)
                l, m = mean(-1.75, -0.7)
                r, n = mean(0.7, 1.75)
                return np.where(
                    np.minimum(np.minimum(k, m), n) > 0.55 * d / np.median(np.diff(t)),
                    0.5 * (l + r) - x,
                    np.nan,
                )

            depthsets = []
            for vals in [y, raw]:
                sums = np.r_[0.0, np.cumsum(vals)]
                ctrl = depth(t[::2])
                scale = 1.4826 * np.nanmedian(abs(ctrl - np.nanmedian(ctrl)))
                depthsets.append(depth(center) / scale)
            scores.append(depthsets)
        scores = np.array(scores)
        count = np.isfinite(scores[:, 0]).sum(0)
        print("width, max epochs", d, count.max())
        if count.max() < 2:
            continue
        for sign in (1, -1):
            g = sign * scores
            # Require both raw and detrended data to favor a pair.
            pair = np.sort(np.nan_to_num(np.min(g, axis=1), nan=-1e6), axis=0)[-2]
            i = pair.argmax()
            print(
                sign,
                "best weaker score in pair",
                round(pair[i], 2),
                "period",
                round(pp[i], 4),
                "shift",
                round(offs.ravel()[i], 3),
                g[:, :, i].round(1),
            )
            out.append(
                dict(
                    width=d,
                    sign=sign,
                    p=pp[i],
                    epoch=t0[i],
                    shift=offs.ravel()[i],
                    weaker=pair[i],
                )
            )
    if out:
        write("gj_pairs.csv", out)


if __name__ == "__main__":
    search(phot())
