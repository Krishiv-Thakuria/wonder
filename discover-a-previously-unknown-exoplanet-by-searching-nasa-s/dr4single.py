"""Dark transiter on either TOI-6257 component. Fit on a subset, then switch sides."""

import model6257 as model
from beatlist import read, write
from pairbins import data, e, p
from pairpredict import catalog
from pair6257 import integrate
from duration6257 import position, separation, central
from dr4history import visits
import numpy as np
from itertools import product


def compute(col, train, method, q, star, mass, radius, ec):
    t, y, sector, n, w, project, m = data(col)
    use = (
        np.ones(len(w), bool)
        if train == "all"
        else np.isin(sector, list(catalog()[train]))
    )
    ar = separation(mass, radius)
    f = position(ar, ec)
    saved = model.ratio
    try:
        model.ratio = q
        result = model.fit(
            (t, y, sector, n, w * use, project, m),
            star,
            0,
            col,
            train,
            f if star == "neighbor" else None,
        )
    finally:
        model.ratio = saved
    b, k = result["impact"], result["k"]
    assert ar * (1 - ec) > 1 + k
    if star == "target":
        z = np.sqrt(
            b * b + (ar * ar - b * b) * np.sin(2 * np.pi * model.grid / (p * 24)) ** 2
        )
        intrinsic = model.occult(z, k, 0.32, 0.22)
        flux = intrinsic * 1e6 / (1 + q)
    else:
        assert abs(central(ar, k, ec) - 2 * np.interp(1 + k, f(0), model.grid)) < 1e-3
        intrinsic = model.occult(f(b), k, 0.4, 0.2)
        flux = intrinsic * q * 1e6 / (1 + q)
    x0 = 24 * (result["btjd80"] - e - 80 * p)
    drift = 24 * 80 * (result["period"] - p)
    dt = abs(t - x0 - drift * (n - 80) / 80)
    shape = np.zeros(len(y))
    for h in np.unique(m):
        ok = m == h
        shape[ok] = np.interp(dt[ok], model.grid, integrate(flux, int(h)), right=0)
    z = project(shape)
    gain = -w * z * (2 * y + z)
    assert abs(gain[use].sum() - result["score"]) < 1e-5
    out = dict(
        method=method,
        ratio=q,
        mass=mass,
        radius=radius,
        ecc=ec,
        **result,
        test=gain[~use].sum() if train != "all" else "",
    )
    old = []
    if star == "neighbor" and train == "all":
        for db, tid, btjd, loss in visits():
            pnew = result["period"]
            hours = 24 * ((btjd - result["btjd80"] + pnew / 2) % pnew - pnew / 2)
            percent = 100 * np.interp(abs(hours), model.grid, intrinsic, right=0)
            if percent > 0:
                old.append(
                    dict(
                        method=method,
                        col=col,
                        radius=radius,
                        ecc=ec,
                        db=db,
                        visit=tid,
                        btjd=btjd,
                        hours=hours,
                        predicted=percent,
                        observed=loss,
                    )
                )
    return out, old


def run():
    np.testing.assert_allclose([model.p, model.e], [p, e], atol=1e-10, rtol=0)
    ratios = {
        v["method"]: float(v["ratio"])
        for v in read("dr4dilution.csv")
        if v["toi"] == "6257"
    }
    tests = []
    history = []
    for col, train in product([0, 1], ["all", "spoc", "qlp"]):
        for method in ["SVO_slope", "Gaia_RP_proxy", "MIT_constant"]:
            q = ratios[method]
            target, _ = compute(col, train, method, q, "target", 1.262, 1.31864, 0.0)
            tests.append(target)
            for mass in [0.22, 0.22 * (q / ratios["TIC"]) ** 0.25]:
                radius = (mass + 0.024) / 1.055
                current = []
                for ec in [0.0, 0.2, 0.4, 0.6, 0.7, 0.75, 0.8, 0.82, 0.85, 0.88, 0.9]:
                    x, old = compute(
                        col, train, method, q, "neighbor", mass, radius, ec
                    )
                    current.append(x)
                    history.extend(old)
                tests += current
                best = max(current, key=lambda x: x["score"])
                print(
                    train,
                    col,
                    method,
                    round(mass, 3),
                    best["ecc"],
                    round(target["score"] - best["score"], 2),
                    round(target["test"] - best["test"], 2) if train != "all" else "",
                    flush=True,
                )
        write("dr4single.csv", tests)
        if history:
            write("dr4singleold.csv", history)


if __name__ == "__main__":
    run()
