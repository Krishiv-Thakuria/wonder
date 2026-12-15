"""Can known orbits alone put a correlated signal at the test frequency?
Post-test diagnostic using the published joint fit. No promotion to a fresh test.
"""

import sys

from legorbit import groups, np, project, read, sample, write
from legtest import points, stats

hosts = ["74156", "187123", "156668"]


def subset():
    write(
        "legthree.csv",
        [
            {k: r[k] for k in ("hostname", "status", "per", "k", "e", "tc", "w")}
            for r in read("clsplanets.csv")
            if r["hostname"] in hosts
        ],
    )


def model(t, row):
    p, k, e, tc, w = [float(row[h]) for h in ("per", "k", "e", "tc", "w")]
    assert 0 <= e < 1
    f0 = np.pi / 2 - w
    u = np.arctan2(np.sqrt(1 - e * e) * np.sin(f0), e + np.cos(f0))
    # Mean anomaly at inferior conjunction under the edge-on approximation
    m = 2 * np.pi * (t - (tc - 2455000)) / p + u - e * np.sin(u)
    m = (m + np.pi) % (2 * np.pi) - np.pi
    E = m.copy()
    for _ in range(14):
        E -= (E - e * np.sin(E) - m) / (1 - e * np.cos(E))
    assert np.max(abs(E - e * np.sin(E) - m)) < 1.0e-9
    f = np.arctan2(np.sqrt(1 - e * e) * np.sin(E), np.cos(E) - e)
    return k * (np.cos(f + w) + e * np.cos(w))


def run():
    prior = groups("legprior.csv")
    planets = read("legthree.csv")
    test = groups("legtest.csv")
    control = groups("legctrltest.csv")
    result = []
    for inst in ("j", "apf"):
        obs = groups("leg" + inst + ".csv")
        for name in hosts:
            orig = obs[name]
            t = np.array([float(r["t"]) for r in orig])
            y = np.array([float(r["rv"]) for r in orig])
            curves = [model(t, r) for r in planets if r["hostname"] == name]
            signal = np.sum(curves, axis=0)
            residual = y - signal
            ctrl = name == "187123"
            table = control if ctrl else test
            nuisance = [
                v
                for v in prior[name]
                if not (ctrl and v["status"] == "K" and float(v["period"]) < 80)
            ]
            data = sample(orig, nuisance, inst)
            _, w, q, _, _ = data
            raw = project(w * y, q)
            predicted = project(w * signal, q)
            res = raw - predicted
            # Keep weights and the nuisance space fixed so contributions add exactly.
            for r in table[name]:
                if (
                    int(r["rank"])
                    not in {"74156": [1], "187123": [1, 2, 3], "156668": [3]}[name]
                ):
                    continue
                _, _, g = points(data, r)
                fraction = np.array([z @ g for z in (raw, predicted, res)]) / (g @ g)
                terms = np.array([project(w * c, q) @ g for c in curves]) / (g @ g)
                assert abs(fraction[1] - terms.sum()) < 1e-6
                value, _ = stats(t, res, g)
                a = dict(
                    name=name,
                    inst=inst,
                    rank=r["rank"],
                    period=r["period"],
                    amplitude=r["amplitude"],
                    raw_fraction=fraction[0],
                    catalog_fraction=fraction[1],
                    left_fraction=fraction[2],
                    first=terms[0],
                    second=terms[1],
                    raw_rms=np.std(y),
                    catalog_resid_rms=np.std(residual),
                    left_score=value["stat"],
                )
                result.append(a)
                print(
                    name,
                    inst,
                    r["rank"],
                    np.round(np.r_[fraction, np.std(residual), value["stat"]], 3),
                )
    write("legexplain.csv", result)


if __name__ == "__main__":
    if "--extract" in sys.argv:
        subset()
    run()
