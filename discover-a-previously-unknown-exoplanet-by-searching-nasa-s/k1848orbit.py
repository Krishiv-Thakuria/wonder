"""Use only the known planet's shape to predict an inner chord, then measure its depth."""

import csv, gzip
from pathlib import Path
import numpy as np
from scipy.stats import median_abs_deviation as mad
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares
from astropy.constants import G, R_sun, R_earth, au
from model6257 import occult
from measure import write


def read(name):
    for folder in (Path.cwd(), Path(__file__).resolve().parent):
        if (folder / name).is_file():
            with open(folder / name) as f:
                return list(csv.DictReader(f))
        if (folder / (name + ".gz")).is_file():
            with gzip.open(folder / (name + ".gz"), "rt") as f:
                return list(csv.DictReader(f))
    raise FileNotFoundError(name)


kic = "9177629"
star = next(v for v in read("insideplan.csv") if v["kic"] == kic)
trial = next(
    v
    for v in read("inside02_pred.csv")
    if v["kic"] == kic and v["rank"] == "1" and v["sign"] == "1"
)
outer, stellar, teff = [float(star[k]) for k in ["p", "r", "teff"]]
inner = float(trial["p"])
exp = 29.4244 / 60
tt = np.arange(-7, 7.00001, 1 / 1200.0)


def axis(p, rho):
    return (G.value * rho * 1000 * (p * 86400) ** 2 / (3 * np.pi)) ** (1 / 3)


def duration(p, a, b, r):
    return (
        p
        * 24
        / np.pi
        * np.arcsin(np.sqrt(max((1 + r) ** 2 - b * b, 0) / (a * a - b * b)))
    )


def model(t, p, a, b, r, limb, shift=0.0):
    theta = tt * (2 * np.pi / (24 * p))
    z = np.hypot(a * np.sin(theta), b * np.cos(theta))
    flux = 1.0e6 * occult(z, r, *limb)
    integral = cumulative_trapezoid(flux, tt, initial=0)
    x = t - shift / 60
    return (
        np.interp(x + exp / 2, tt, integral) - np.interp(x - exp / 2, tt, integral)
    ) / exp


class Rows:
    def __init__(self, table, name, channel):
        arr = [r for r in table if r["kind"] == name]
        self.t = t = np.array([float(r["hour"]) for r in arr])
        self.q = q = np.array([int(r["q"]) for r in arr])
        self.tag = np.array([r["tag"] for r in arr])
        self.cycle = c = np.array([int(r["cycle"]) for r in arr])
        y = np.array([float(r[channel]) for r in arr])
        # Relative scatter comes only from the edges of the windows.
        sigma = np.zeros_like(t)
        for j in np.unique(q):
            sigma[q == j] = mad(y[(q == j) & (abs(t) > 2.5)], scale="normal")
        assert sigma.min() > 0
        self.sigma = sigma
        _, self.idx = np.unique(c, return_inverse=True)
        self.t0 = t - self.average(t)
        self.var = self.average(self.t0**2)
        self.y = self.project(y)

    def average(self, z):
        k = self.idx
        return (np.bincount(k, weights=z) / np.bincount(k))[k]

    def project(self, z):
        return (
            z - self.average(z) - self.t0 * self.average(z * self.t0) / self.var
        ) / self.sigma


def fit(rows, rho, limb):
    a = axis(outer, rho)

    def residual(v):
        b, r, m = v
        return rows.y - rows.project(model(rows.t, outer, a, b, r, limb, m))

    choices = [
        least_squares(
            residual,
            [b, 0.016, 0],
            bounds=([0.0, 0.003, -14], [1.014, 0.05, 14]),
            x_scale=[0.03, 0.01, 5],
            max_nfev=70,
        )
        for b in [0.64, 0.93, 0.991]
    ]
    u = min(choices, key=lambda v: v.cost)
    b, r, m = u.x
    return dict(
        impact=b,
        k=r,
        minutes=m,
        hours=duration(outer, a, b, r),
        score=rows.y @ rows.y - u.fun @ u.fun,
        r_earth=r * stellar * (R_sun / R_earth).value,
        inclination=np.rad2deg(np.arccos(b / a)),
    )


def test(rows, rho, limb, impact, split):
    a = axis(inner, rho)
    b = impact * a / axis(outer, rho)
    r0 = 0.005
    shape = model(rows.t, inner, a, b, r0, limb)
    z = rows.project(shape)
    selected = {
        "all": np.ones(len(z), bool),
        "search": rows.tag == "train",
        "later": rows.tag != "train",
        "check": rows.tag == "check",
        "confirm": rows.tag == "confirm",
        "odd": rows.cycle % 2 == 1,
        "even": rows.cycle % 2 == 0,
    }[split]
    num = z * rows.y
    den = z * z
    v = num[selected].sum() / den[selected].sum()
    r = np.sqrt(max(v, 0)) * r0
    q = rows.q[selected]
    i = np.unique(q)
    top = np.bincount(q, weights=num[selected])[i]
    bot = np.bincount(q, weights=den[selected])[i]
    drop = (top.sum() - top) / (bot.sum() - bot)
    err = drop.std() * np.sqrt(len(i) - 1)
    unit = 1.0e6 * occult(np.array([b]), r0, *limb)[0]
    return dict(
        split=split,
        n=len(np.unique(rows.cycle[selected])),
        quarters=len(i),
        same_sign=(top > 0).sum(),
        b=b,
        template_h=duration(inner, a, b, r0),
        scale=v,
        center_ppm=v * unit,
        drop_err=err * unit,
        min_drop=drop.min() * unit,
        z_naive=v * np.sqrt(bot.sum()),
        r_earth=r * stellar * (R_sun / R_earth).value,
        a_au=a * stellar * (R_sun / au).value,
        t_zero=teff / np.sqrt(2 * a),
    )


def run():
    table = read("k1848shape.csv")
    rho = float(star["rho"])
    fits = []
    out = []
    for col in ["corr", "raw"]:
        lead = Rows(table, "known", col)
        bank = {r: Rows(table, r, col) for r in ["forecast", "half"]}
        for scale, limb in [
            (1.0, (0.5, 0.2)),
            (0.8, (0.5, 0.2)),
            (1.2, (0.5, 0.2)),
            (1.0, (0.35, 0.15)),
            (1.0, (0.65, 0.1)),
        ]:
            dens = scale * rho
            prefix = dict(col=col, dens=dens, u=limb[0], v=limb[1])
            known = fit(lead, dens, limb)
            fits.append(dict(**prefix, **known))
            if scale == 1 and limb[0] == 0.5:
                print(col, known, flush=True)
            for kind, rows in bank.items():
                for split in [
                    "all",
                    "search",
                    "later",
                    "check",
                    "confirm",
                    "odd",
                    "even",
                ]:
                    v = test(rows, dens, limb, known["impact"], split)
                    out.append(dict(**prefix, kind=kind, **v))
                    if split in ["all", "later"] and scale == 1 and limb[0] == 0.5:
                        print(
                            col,
                            kind,
                            split,
                            np.round(
                                [
                                    v[k]
                                    for k in [
                                        "b",
                                        "template_h",
                                        "center_ppm",
                                        "drop_err",
                                        "r_earth",
                                        "z_naive",
                                        "t_zero",
                                    ]
                                ],
                                3,
                            ),
                            flush=True,
                        )
    write("k1848outside.csv", fits)
    write("k1848inside.csv", out)


if __name__ == "__main__":
    run()
