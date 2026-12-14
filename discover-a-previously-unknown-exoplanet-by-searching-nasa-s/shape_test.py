"""Diluted eclipse plausibility for the closest cataloged TOI-4298 neighbor."""

from follow import *
import requests, json
from pathlib import Path


def cone():
    f = Path("ticcone.json")
    if not f.exists():
        payload = {
            "service": "Mast.Catalogs.Tic.Cone",
            "params": {"ra": 35.9881738, "dec": -34.1099476, "radius": 0.009},
            "format": "json",
            "pagesize": 50,
            "page": 1,
        }
        r = requests.post(
            "https://mast.stsci.edu/api/v0/invoke",
            data={"request": json.dumps(payload)},
            timeout=45,
        )
        r.raise_for_status()
        f.write_bytes(r.content)
    mags = {int(z["ID"]): float(z["Tmag"]) for z in json.loads(f.read_text())["data"]}
    ratio = 10 ** (-0.4 * (mags[632015734] - mags[146282666]))
    return ratio / (1 + ratio)


nodes, weights = np.polynomial.legendre.leggauss(32)


def blocked(z, k, limb):
    # Integrate fully covered annuli and arcs over the stellar disk.
    a, b = limb
    lo = np.minimum(1, abs(z - k))
    hi = np.minimum(1, z + k)
    r = lo[:, None] + (hi - lo)[:, None] * (nodes + 1) / 2
    mu = np.sqrt(np.maximum(0, 1 - r * r))
    phi = np.arccos(
        np.clip(
            (r * r + z[:, None] ** 2 - k * k) / (2 * r * np.maximum(1e-12, z[:, None])),
            -1,
            1,
        )
    )
    parcial = (
        (hi - lo)
        * np.sum(weights * r * phi * (1 - a * (1 - mu) - b * (1 - mu) ** 2), axis=1)
        / np.pi
    )
    h = np.clip(k - z, 0, 1) ** 2
    full = (
        (1 - a - b) * h
        + (a + 2 * b) * 2 / 3 * (1 - (1 - h) ** 1.5)
        - b * (h - 0.5 * h * h)
    )
    return (full + parcial) / (1 - a / 3 - b / 6)


def profile(x, v, scale, limb):
    k, f, d, shift = v
    b = f * (1 + k)
    t = (x[:, None] + np.arange(-4, 5, 2) / 1440).ravel()
    z = np.sqrt(b * b + ((1 + k) ** 2 - b * b) * (2 * (t - shift) / d) ** 2)
    return 1e6 * scale * blocked(z, k, limb).reshape(len(x), 5).mean(1)


def evaluate(a, scale, degree=1, flux=2, limb=(0.4, 0.24)):
    ep, p = 4187.93096, 9.99498949
    a = a[
        (abs((a[:, 0] - 1398.33255 + 14.448151) % 28.896302 - 14.448151) > 0.37)
        & (abs(a[:, 0] - ep - 10 * p) > 1)
    ]
    q = chunks(a, p, ep, col=flux, deg=degree)
    # Coadd ten-minute bins per event before comparing predictions.
    grid = np.arange(-28, 29) / 144
    values = []
    ws = []
    for n in np.unique(q[:, 3]):
        t, y, err, *_ = q[q[:, 3] == n].T
        j = np.rint(t * 144).astype(int) + 28
        ok = (j >= 0) & (j < len(grid))
        values.append(
            np.bincount(j[ok], weights=-y[ok] / err[ok] ** 2, minlength=len(grid))
        )
        ws.append(np.bincount(j[ok], weights=1 / err[ok] ** 2, minlength=len(grid)))
    w = np.array(ws)
    sums = np.array(values)
    y = sums.sum(0) / w.sum(0)
    scores = []
    for fraction in [1 - scale, scale]:

        def fun(v):
            return (y - profile(grid, v, fraction, limb)) * np.sqrt(w.sum(0))

        k0 = np.sqrt(0.000266 / fraction)
        fits = [
            least_squares(
                fun,
                [k0, b, 0.24, 0],
                bounds=([0.005, 0.0001, 0.1, -0.04], [0.95, 0.97, 0.44, 0.04]),
                max_nfev=150,
            )
            for b in [0.02, 0.55, 0.85]
        ]
        fit = min(fits, key=lambda r: r.cost)
        pred = profile(grid, fit.x, fraction, limb)
        scores.append(np.sum(w * pred**2 - 2 * pred * sums, axis=1))
        print(
            "flux,degree,limb,fraction",
            flux,
            degree,
            limb,
            round(fraction, 6),
            "k,b,T14 h,shift min,chi2",
            np.round(
                [
                    fit.x[0],
                    fit.x[1] * (1 + fit.x[0]),
                    fit.x[2] * 24,
                    fit.x[3] * 1440,
                    2 * fit.cost,
                ],
                4,
            ),
            flush=True,
        )
        if degree == 1 and flux == 2 and limb == (0.4, 0.24):
            plt.plot(grid * 24, -pred, label="Target" if fraction > 0.5 else "Neighbor")
    delta = scores[1] - scores[0]
    print(
        "neighbor minus target",
        round(delta.sum(), 2),
        "event scatter SE",
        round(delta.std(ddof=1) * np.sqrt(len(delta)), 2),
        "favoring target",
        sum(delta > 0),
    )
    if degree == 1 and flux == 2 and limb == (0.4, 0.24):
        plt.errorbar(
            grid * 24, -y, 1 / np.sqrt(w.sum(0)), fmt=".", color="k", ms=3, alpha=0.55
        )
        plt.legend()
        plt.xlabel("Hours from predicted center")
        plt.ylabel("Relative flux (ppm)")
        plt.title("TOI-4298   /   two possible sources of the short signal")
        plt.tight_layout()
        plt.savefig("shapes.png", dpi=160)


if __name__ == "__main__":
    a = load("146282666")
    scale = cone()
    for f in [2, 3]:
        for deg in [1, 2]:
            evaluate(a, scale, deg, f)
    evaluate(a, scale, limb=(0, 0))
    evaluate(a, scale, limb=(0.6, 0.15))
