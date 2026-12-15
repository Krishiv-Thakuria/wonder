"""Compare bright and faint solutions without selecting on test performance."""

from beatlist import read, write
from itertools import product
import numpy as np


def run():
    table = read("dr4single.csv")
    old = read("dr4singleold.csv")
    assert len(table) == 414
    print("numerical nonconvergence", sum(r["converged"] != "1" for r in table))
    out = []
    for train, col in product(["all", "spoc", "qlp"], "01"):
        z = []
        for method in dict.fromkeys(r["method"] for r in table):
            sub = [
                r
                for r in table
                if (r["group"], r["col"], r["method"]) == (train, col, method)
            ]
            (target,) = [r for r in sub if r["mode"] == "target"]
            for mass in dict.fromkeys(
                r["mass"] for r in sub if r["mode"] == "neighbor"
            ):
                a = [r for r in sub if r["mass"] == mass]
                assert len(a) == 11
                f = max(a, key=lambda r: float(r["score"]))
                (circ,) = [r for r in a if float(r["ecc"]) == 0.0]
                use = "score" if train == "all" else "test"
                d = dict(
                    train=train,
                    col=col,
                    method=method,
                    mass=mass,
                    radius=f["radius"],
                    ecc=f["ecc"],
                    k=f["k"],
                    duration=f["duration"],
                    target=target[use],
                    neighbor=f[use],
                    delta=float(target[use]) - float(f[use]),
                    vs_circular=float(target[use]) - float(circ[use]),
                    converged=int(target["converged"] == "1" and f["converged"] == "1"),
                )
                for db in ["Gaia", "PanSTARRS"]:
                    v = [
                        r
                        for r in old
                        if r["db"] == db
                        and all(
                            f[k] == r[k] for k in ("method", "col", "radius", "ecc")
                        )
                    ]
                    d[db] = (
                        max((float(r["predicted"]) for r in v), default=0)
                        if train == "all"
                        else ""
                    )
                z.append(d)
        out += z
        print(
            train,
            col,
            "wins",
            sum(r["delta"] > 0 for r in z),
            "nonconverged",
            sum(1 - r["converged"] for r in z),
        )
        for k in ["delta", "vs_circular", "ecc", "duration"] + (
            ["Gaia", "PanSTARRS"] if train == "all" else []
        ):
            a = [float(r[k]) for r in z]
            print(k, round(min(a), 2), round(max(a), 2))
    write("dr4singleresult.csv", out)


if __name__ == "__main__":
    run()
