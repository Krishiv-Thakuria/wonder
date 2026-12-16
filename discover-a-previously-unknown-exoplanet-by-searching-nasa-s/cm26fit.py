"""Can omitting the visible pulse recover the previously predicted long crossing?"""

from cm26sky import stamp, fits, np, write, source
from cmlong import reference, assess
from cmshape import losses, array, statekeys
from cmwindow import p, e
from scipy.stats import median_abs_deviation as mad


def curves(H):
    t = H["t"]
    with fits.open(H["file"]) as h:
        a = h[1].data
        bg = a["FLUX_BKG"][(a["QUALITY"] == 0) & np.isfinite(a["TIME"])].astype(float)
    X, Y = H["xx"], H["yy"]
    fixed = [H["template"], np.ones_like(X), X, Y]
    gy, gx = np.gradient(H["template"])
    j = np.hypot(X, Y) <= 4.6
    s = np.median(H["err"][:, j], axis=0)
    out = []
    signals = []
    for key, basis in [
        ("plane", fixed),
        ("motion", fixed + [gx, gy]),
        ("neighbor", fixed + list(H["src"][1:])),
    ]:
        A = np.column_stack([b[j] / s for b in basis])
        B = np.linalg.pinv(A)[0] / s
        flux = (H["pix"][:, j] + bg[:, j]) @ B
        z = (flux / np.median(flux) - 1) * 1e6
        # Remove pointing dependence fitted elsewhere in same sector.
        dx = H["pointing"] - np.median(H["pointing"], axis=0)
        ok = H["finite"] & (H["outside"] > 0.065) & (abs(t - 2011.3) > 1)
        near = ok & (abs(z - np.median(z[ok])) < 3 * mad(z[ok], scale="normal"))
        c = np.linalg.lstsq(
            np.column_stack([np.ones(len(t)), dx])[near], z[near], rcond=None
        )[0]
        out.append(key)
        signals.append(z - dx @ c[1:])
    return out, np.array(signals).T


def run():
    H = stamp(26)
    t = H["t"]
    tags, y = curves(H)
    hour = (t - e + p * 11) * 24
    take = (
        (hour >= -13) & (hour <= -1.5) & (H["outside"] > 0.047 + 1 / 1440) & H["finite"]
    )
    u = t[take]
    minute = (u - 2011) * 1440
    sig = mad(
        np.diff(y[H["outside"] > 0.064], axis=0), scale="normal", axis=0
    ) / np.sqrt(2)
    x = hour[take]
    fit = []
    for r in source("cmquiet_sap6.csv"):
        if r["omit"] != "26":
            continue
        v = array(r, statekeys)
        sub = u[:, None] + np.arange(-2, 3) * 0.4 / 1440
        z = (
            losses(sub.ravel(), v, float(r["earth"]), h=0.025)
            .sum(0)
            .reshape((-1, 5))
            .mean(1)
        )
        for h, key in enumerate(tags):
            for w in [0, 6]:
                light = y[take, h].copy()
                if w:
                    light -= reference(t, y[:, [h, h]], u, w)[:, 0]
                for label, m in [
                    ("all", np.ones(len(u), bool)),
                    ("pulse", (minute < 163) | (minute > 216)),
                    ("broad", (minute < 125) | (minute > 250)),
                ]:
                    for order in [1, 2]:
                        a = assess(x[m], light[m], z[m], sig[h], order)
                        fit.append(
                            dict(
                                model=r["group"],
                                pixels=key,
                                cycles=w,
                                mask=label,
                                order=order,
                                **a[0],
                            )
                        )
    write("cm26fit.csv", fit)
    for m in ("all", "pulse", "broad"):
        for k in tags:
            q = [r["gain"] for r in fit if r["mask"] == m and r["pixels"] == k]
            print(
                m, k, len(q), sum(v > 0 for v in q), round(min(q), 2), round(max(q), 2)
            )


if __name__ == "__main__":
    run()
