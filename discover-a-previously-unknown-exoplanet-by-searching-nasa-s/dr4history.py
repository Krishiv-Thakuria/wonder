"""Compare revised binary solutions with the old planet benchmark and other telescopes."""

from beatlist import read, write
from pairbins import e, p
import pair6257 as pair
import numpy as np


def visits():
    ps1 = {r["name"]: r for r in read("pairps1meta.csv")}
    for r in read("pairps1.csv"):
        if r["measured"] == "1":
            yield (
                "PanSTARRS",
                r["name"],
                float(ps1[r["name"]]["btjd"]),
                float(r["quad"]),
            )
    for r in read("dr4result.csv"):
        if r["star"] == "6257f":
            yield "Gaia", r["transit_id"], float(r["btjd"]), float(r["g_depth"])


def forecast(r):
    q = float(r["flux_ratio"])
    light = q / pair.ratio if int(r["scale_mass"]) else 1.0
    base, grid = pair.ratio, pair.grid
    try:
        pair.ratio = q / light
        pair.grid = np.arange(0, 901) / 60
        x = [float(r[k]) for k in ["t0", "drift", "q", "b", "ecc_signed"]]
        models, notes = pair.models(x, 4, 1, light)
        np.testing.assert_allclose(
            [float(r[k]) for k in notes], list(notes.values()), rtol=1e-7
        )
        for db, tid, t, depth in visits():
            cycle = round((t - e) / p)
            idx = (cycle + int(r["parity"])) % 2
            hours = (t - e - cycle * p) * 24 - x[0] - x[1] * (cycle - 80) / 80
            loss = (
                np.interp(abs(hours), pair.grid, models[idx], right=0)
                * (1 + q)
                / (1e4 * q)
            )
            yield dict(
                db=db,
                visit=tid,
                btjd=t,
                offset_hours=hours,
                cycle=cycle,
                expected_pct=loss,
                measured_pct=depth,
            )
    finally:
        pair.ratio, pair.grid = base, grid


def run():
    alt = read("dr4pair.csv")
    planet = [v for v in read("pairpredict.csv") if v["kind"] == "planet"]
    out = []
    checks = []
    for how, scale in dict.fromkeys((r["method"], r["scale_mass"]) for r in alt):
        for col in ["0", "1"]:
            for name in ["all", "spoc", "qlp"]:
                a = [
                    r
                    for r in alt
                    if (r["method"], r["scale_mass"], r["col"], r["train"])
                    == (how, scale, col, name)
                ]
                assert len(a) == 2
                best = max(a, key=lambda z: float(z["train_gain"]))
                (target,) = [r for r in planet if (r["col"], r["train"]) == (col, name)]
                gain = "train_gain" if name == "all" else "test_gain"
                d = float(target[gain]) - float(best[gain])
                row = dict(
                    method=how,
                    scale=scale,
                    col=col,
                    train=name,
                    parity=best["parity"],
                    ecc=best["ecc_signed"],
                    planet=target[gain],
                    binary=best[gain],
                    delta=d,
                )
                out.append(row)
                if name == "all":
                    history = list(forecast(best))
                    checks.extend(dict(**row, **z) for z in history)
                    print(how, scale, col, round(d, 2), "gain difference")
                    for db in ["Gaia", "PanSTARRS"]:
                        data = [z for z in history if z["db"] == db]
                        z = max(data, key=lambda a: a["expected_pct"])
                        print(
                            db,
                            len(data),
                            *(
                                round(z[v], 2)
                                for v in ["expected_pct", "measured_pct", "btjd"]
                            )
                            if z["expected_pct"] > 0
                            else ["none"],
                        )
    write("dr4compare.csv", out)
    write("dr4history.csv", checks)


if __name__ == "__main__":
    run()
