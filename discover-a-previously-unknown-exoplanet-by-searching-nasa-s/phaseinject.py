"""Sensitivity at an injected clock, without using any of the reserved quarters."""

from cbphase import read, write, raw, build, speeds, widths, np
from cbtest import events, shifted
import sys


def run(v):
    k = v["kic"]
    rng = np.random.default_rng(82100 + int(k))
    b = float(v["p"])
    # Make the period and epoch independent of real transit depths.
    p = rng.uniform(4.07 * b, min(8.83 * b, 138))
    phase = int(rng.uniform(0, 50 * p))
    e = 100 + phase / 50
    u = rng.choice(speeds)
    d = rng.choice(widths)
    offsets = np.column_stack((np.zeros(18), rng.uniform(size=(18, 512))))
    out = []
    for depth in (0, 500, 1000, 2000):
        sig = (p, e, d, u, depth)
        result = build(v, raw(v, "train", add=sig), u, [d])[0]
        r = dict(
            kic=k, epoch=e, period=p, speed=u, width=d, depth=depth, sign=1, phase=phase
        )
        cycle, x, q, z = events(result, r)
        test, n = shifted(result, r, offsets)
        score = test.min(1)
        assert n[0] == len(cycle) and np.allclose(
            test[0], z.sum(0) / np.sqrt(max(1, len(q)))
        )
        out.append(
            dict(
                **r,
                n=len(cycle),
                nq=len(set(q)),
                positive=sum(z.min(1) > 0),
                pdc=test[0, 0],
                sap=test[0, 1],
                weak=score[0],
                ge=sum(score[1:] >= score[0]),
            )
        )
    return out


def evaluate(rows):
    for d in ("0", "500", "1000", "2000"):
        z = [v for v in rows if v["depth"] == d]
        good = [v for v in z if int(v["n"]) >= 6 and int(v["nq"]) >= 3]
        assert len(z) == len({v["kic"] for v in z})
        assert all(
            abs(float(v["weak"]) - min(float(v["sap"]), float(v["pdc"]))) < 1.0e-8
            for v in z
        )
        print(
            d,
            len(z),
            len(good),
            round(np.median([float(v["weak"]) for v in good]), 2),
            sum(float(v["weak"]) >= 6 for v in good),
            sum(float(v["weak"]) >= 6 and v["ge"] == "0" for v in good),
        )


if __name__ == "__main__":
    if "--measure" in sys.argv:
        out = []
        for v in read("cbstars.csv"):
            out += run(v)
            print(v["kic"], len(out), flush=True)
        write("phaseinject.csv", out)
    evaluate(read("phaseinject.csv"))
