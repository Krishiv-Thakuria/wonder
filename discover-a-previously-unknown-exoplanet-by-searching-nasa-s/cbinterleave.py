"""Do the same excursions recur in the unselected cycles of the binary stars?"""

import sys

from scipy.optimize import brentq

import cbphase
from beatlist import write
from cbflux import dt, fold, leg, np, prepare, profile, read, start


def passes():
    return [
        r
        for r in read("cbjoint.csv")
        if int(r["joint_first_pass"]) or int(r["joint_all_pass"])
    ]


def measure():
    stars = {r["kic"]: r for r in read("cbstars.csv")}
    out = []
    for idx, r in enumerate(passes()):
        k = r["kic"]
        v = stars[k]
        p, b, h, d, e, speed = [
            float(r[c])
            for c in ("period", "binary", "shift", "width", "epoch", "speed")
        ]
        t0 = float(v["t0"])
        copies = round(p / b)
        assert abs(p / b - copies) < 0.002
        for part in ["train", "test"]:
            if r["method"] == "phase":
                frame = cbphase.build(v, cbphase.raw(v, part), speed, [d])[0]
            else:
                frame = profile(prepare(v, part), h, [d])[0]
            for slot in range(copies):
                # Preserve the original grid and small drift, shifting only by whole stellar orbits.
                for cycle in range(-1, 1 + int(np.ceil(1500 / p))):
                    a = float(r["phase"]) + cycle * (p * 50) + slot * b * 50
                    ix = int(np.floor(a + 0.5))
                    if ix < 0 or ix >= len(frame) or not frame[ix, 2]:
                        continue
                    q = int(frame[ix, 2]) - 1
                    assert leg(q) == part
                    x = start + dt * a
                    t = brentq(
                        lambda z: z + h * np.sin((z - t0) * 2 * np.pi / b) - x,
                        x - h - 0.001,
                        x + h + 0.001,
                    )
                    ph = fold(t, t0, b)
                    distance = min(
                        abs(ph) - 0.8 * float(v["pwidth"]),
                        abs(fold(ph, float(v["sep"]), 1)) - 0.8 * float(v["swidth"]),
                    )
                    z = frame[ix, :2] * int(r["sign"])
                    out.append(
                        dict(
                            id=idx,
                            kic=k,
                            part=part,
                            q=q,
                            slot=slot,
                            cycle=cycle,
                            projected=start + dt * ix,
                            time=t,
                            binary_phase=ph,
                            mask_margin_h=24 * (distance * b - 0.032),
                            pdc=float(z[0]),
                            sap=float(z[1]),
                        )
                    )
    write("cbinterleave.csv", out)


def audit():
    table = read("cbinterleave.csv")
    rows = []
    for j, r in enumerate(passes()):
        for part in ["train", "test"]:
            keep = [v for v in table if int(v["id"]) == j and v["part"] == part]
            chosen = [v for v in keep if int(v["slot"]) == 0]
            off = [v for v in keep if int(v["slot"]) != 0]
            pr = "held_" if part == "test" else ""
            assert len(chosen) == int(r[pr + "n"])
            expected = min(
                sum(float(x[c]) for x in chosen) for c in ["pdc", "sap"]
            ) / np.sqrt(len(chosen))
            assert abs(expected - float(r[pr + "score"])) < 1.0e-6
            calc = lambda s: np.array([[x["pdc"], x["sap"]] for x in s], float)
            a = calc(chosen)
            z = calc(off)
            row = dict(
                id=j,
                kic=r["kic"],
                part=part,
                method=r["method"],
                sign=r["sign"],
                rank=r["rank"],
                period=r["period"],
                ratio=float(r["period"]) / float(r["binary"]),
                n=len(a),
                positive=int(sum(a.min(1) > 0)),
                mean=a.mean(0).min(),
                outside=sum(float(v["mask_margin_h"]) > 0 for v in chosen),
                off_n=len(z),
                off_positive=int(sum(z.min(1) > 0)),
                off_mean=z.mean(0).min(),
                margin_h=np.median([float(v["mask_margin_h"]) for v in chosen]),
            )
            rows.append(row)
            if part == "test":
                print(
                    j,
                    r["kic"],
                    r["sign"],
                    row["positive"],
                    len(a),
                    row["off_positive"],
                    len(z),
                    np.round([row["mean"], row["off_mean"], row["margin_h"]], 2),
                )
    write("cbcomparison.csv", rows)


if __name__ == "__main__":
    if "--measure" in sys.argv:
        measure()
    audit()
