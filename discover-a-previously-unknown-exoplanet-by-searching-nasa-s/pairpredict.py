"""Retrospectively swap the TESS sectors used for fitting and comparing physical shapes."""

from pathlib import Path

from beatlist import read
from pair6257 import fit, grid, integrate, np, occult, optimizer, ratio, solve, write
from pairbins import data, e, p

base = Path(__file__).parent


def catalog():
    by = {
        name: {int(r["sector"]) for r in read(base / f"windows6257_{name}.csv")}
        for name in ("spoc", "qlp")
    }
    assert not by["spoc"] & by["qlp"]
    return by


def planet(obs, col):
    r = fit(obs, "target", 0, col, "combined")
    k, b, h = r["k"], r["impact"], r["duration"]
    x0 = 24 * (r["btjd80"] - (e + 80 * p))
    drift = 24 * 80 * (r["period"] - p)
    z = np.sqrt(
        b * b
        + ((1 + k) ** 2 - b * b)
        * (np.sin(2 * np.pi * grid / (p * 24)) / np.sin(np.pi * h / (p * 24))) ** 2
    )
    profile = occult(z, k, 0.32, 0.22) * 1.0e6 / (1 + ratio)
    t, y, sec, n, w, project, m = obs
    dx = abs(t - x0 - drift * (n - 80) / 80)
    loss = np.zeros(len(t))
    for u in np.unique(m):
        loss[m == u] = np.interp(dx[m == u], grid, integrate(profile, int(u)), right=0)
    return dict(
        t0=x0,
        drift=drift,
        h1=h,
        h2=h,
        d1=profile[0],
        d2=profile[0],
        score=r["score"],
        parity=0,
        q="",
        b=b,
        ecc_signed="",
        delay=0.0,
    ), loss


def binary(obs, col, slack):
    r = max(
        [solve(col, 4.0, 1.0, 1.0, parity, slack, obs) for parity in range(2)],
        key=lambda z: z["score"],
    )
    objective = optimizer(obs, 4.0, 1.0, 1.0, r["parity"], slack)
    parameters = [r[k] for k in ["t0", "drift", "q", "b", "ecc_signed", "delay"]]
    _, _, loss = objective(parameters, True)
    return r, loss


def fitset():
    by = catalog()
    out = []
    events = []
    curves = []
    for col in (0, 1):
        obs = data(col)
        t, y, sec, n, w, project, m = obs
        assert set(sec) <= by["spoc"] | by["qlp"]
        for name in ["all", "spoc", "qlp"]:
            train = (
                np.ones(len(y), bool) if name == "all" else np.isin(sec, list(by[name]))
            )
            masked = (*obs[:4], w * train, *obs[5:])
            for kind in ["planet", "pair", "relaxed"]:
                r, loss = (
                    planet(masked, col)
                    if kind == "planet"
                    else binary(masked, col, kind == "relaxed")
                )
                v = project(loss)
                gain = -w * v * (2 * y + v)
                assert abs(sum(gain[train]) - r["score"]) < 0.0001
                basic = dict(col=col, train=name, kind=kind)
                row = dict(
                    **basic,
                    **{
                        k: r[k]
                        for k in [
                            "t0",
                            "drift",
                            "q",
                            "b",
                            "ecc_signed",
                            "delay",
                            "parity",
                            "h1",
                            "h2",
                            "d1",
                            "d2",
                        ]
                    },
                    train_gain=gain[train].sum(),
                    test_gain=gain[~train].sum() if name != "all" else "",
                )
                out.append(row)
                print(
                    name,
                    col,
                    kind,
                    round(sum(gain[train]), 2),
                    round(sum(gain[~train]), 2),
                    flush=True,
                )
                for j in np.unique(n):
                    z = n == j
                    events.append(
                        dict(
                            **basic,
                            sector=int(sec[z][0]),
                            cycle=int(j),
                            used=int(train[z][0]),
                            gain=gain[z].sum(),
                            norm=sum(w[z] * v[z] ** 2),
                            cross=-sum(w[z] * v[z] * y[z]),
                        )
                    )
                if name == "all" and kind != "relaxed":
                    for h, i, obsflux, model, dep in zip(t, n, y, v, loss):
                        curves.append(
                            dict(
                                **basic,
                                cycle=int(i),
                                hour=h,
                                y=obsflux,
                                model=-model,
                                depth=dep,
                            )
                        )
            write("pairpredict.csv", out)
            write("pairevents.csv", events)
    import csv
    import gzip

    with gzip.open("paircurves.csv.gz", "wt") as f:
        writer = csv.DictWriter(f, fieldnames=list(curves[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(curves)


if __name__ == "__main__":
    fitset()
