"""Reintroduce known masks and compare all passed controls at fixed timing."""

from raysearch import controls, np, source, series, write
from suncheck import parts, summarize


def run():
    passed = [r for r in source("rayheldctrl.csv") if int(r["both_pass"])]
    out = []
    for k, c, files, m in controls():
        test = [r for r in passed if r["kic"] == k]
        if not test:
            continue
        clean = series(files[1::3], m + [c])
        for r in test:
            z = summarize(parts(clean, r, int(r["sign"]))[0])
            p, e, d = [float(c[s]) for s in ["p", "t", "dur"]]
            off = ((float(r["e"]) - e + p / 2) % p - p / 2) * 24
            out.append(
                dict(
                    kic=k,
                    name=c["name"],
                    rank=r["rank"],
                    sign=r["sign"],
                    recovered=r["hit"],
                    ratio=float(r["p"]) / p,
                    delta_hr=off,
                    reference_hr=d,
                    before=r["stat"],
                    after=z["stat"],
                    quarters=z["nq"],
                )
            )
            print(
                c["name"],
                r["sign"],
                np.round([float(r["stat"]), z["stat"]], 2),
                z["nq"],
            )
    assert len(out) == len(passed)
    write("rayremove.csv", out)


if __name__ == "__main__":
    run()
