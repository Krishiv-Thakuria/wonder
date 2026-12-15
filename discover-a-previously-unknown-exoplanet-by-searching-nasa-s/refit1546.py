"""Measure eclipse centers directly with three local baseline models."""

from beatprofile import leg, path, known, np
from beatlist import read, write
from scipy.ndimage import gaussian_filter1d
import sys


def fit(x, y, slope, grid, template):
    dt = np.arange(-25, 25.01, 0.05)
    models = np.interp(x[:, None] - dt[None, :] / 1440, grid, template)
    answers = {}
    for method in ["flat", "outside", "free"]:
        yy = y - (slope * x if method == "outside" else 0.0)
        X = (
            np.column_stack((np.ones(len(x)), x))
            if method == "free"
            else np.ones((len(x), 1))
        )
        Q = np.linalg.qr(X)[0]
        z = yy - Q @ (Q.T @ yy)
        m = models - Q @ (Q.T @ models)
        score = (z @ m) / np.sqrt(np.sum(m * m, axis=0))
        winner = score.argmax()
        answers[method] = round(float(dt[winner]), 3)
    return answers


def extract(rows):
    obs = []
    for q in sorted({int(v["q"]) for v in rows}):
        assert leg(q) == "train"
        with np.load(path("5475431", q)) as f:
            t, y = f["t"], f["y"][0].astype(float)
        p, e, h = known("5475431")[2][0]
        y = (y / np.median(y[abs((t - e + p / 2) % p - p / 2) > h]) - 1) * 1.0e6
        for v in rows:
            if int(v["q"]) != q:
                continue
            x0 = float(v["t"])
            sel = abs(t - x0) < 0.075
            x = t[sel] - x0
            if len(x) < 6 or min(sum(x > 0), sum(x < 0)) < 3:
                continue
            obs.append((v, x, y[sel]))
    out = []
    for q in sorted({int(v["q"]) for v in rows}):
        # The template for a given quarter excludes every light sample from that quarter.
        pieces = [
            np.column_stack((x, y - float(v["level"]) - float(v["slope"]) * x))
            for v, x, y in obs
            if int(v["q"]) != q
        ]
        t, flux = np.vstack(pieces).T
        grid = np.arange(-35, 36) * 0.002
        curve = np.array([np.median(flux[abs(t - u) < 0.001]) for u in grid])
        assert np.isfinite(curve).all()
        template = gaussian_filter1d((curve + curve[::-1]) / 2, 1.4)
        for v, x, y in obs:
            if int(v["q"]) != q:
                continue
            alt = fit(x, y, float(v["slope"]), grid, template)
            out.append(
                dict(
                    q=q,
                    t=v["t"],
                    tabulated=v["timing"],
                    slope=v["slope"],
                    cycle=v["cycle"],
                    **alt,
                )
            )
    write("refit1546.csv", out)


def summarize(rows):
    a = lambda f: np.array([float(v[f]) for v in rows])
    t = a("t")
    ph = 2 * np.pi * (t - 800) / a("cycle")
    x = np.column_stack((np.ones(len(ph)), (t - 800) / 750, np.sin(ph), np.cos(ph)))
    print(len(t), "events")
    for field in ("tabulated", "flat", "outside", "free"):
        z = a(field)
        amp = np.linalg.norm(np.linalg.lstsq(x, z, rcond=None)[0][2:])
        print(
            field,
            "edge",
            sum(abs(z) >= 24.999),
            "r(slope)",
            round(np.corrcoef(z, a("slope"))[0, 1], 3),
            "r(O-C)",
            round(np.corrcoef(z, a("tabulated"))[0, 1], 3),
            "sigma",
            round(z.std(), 3),
            "amp",
            round(amp, 3),
        )


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        extract(read("slopes1546.csv"))
    summarize(read("refit1546.csv"))
