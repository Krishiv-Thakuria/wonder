"""Retrospective check on three familiar fields. They never enter the new sample."""

from hold109 import evaluate
from compact109 import cache, collect, write, read, Path
from scan109 import run
from rapidhost import inputs
from sector84 import targets
from astropy.io import fits


def controls():
    cache.mkdir(exist_ok=True)
    cases = []
    for line, fs in targets():
        k, m, *_ = inputs(line)
        if k not in ["229650439", "237204346", "317597583"]:
            continue
        for f in fs:
            collect(f)
        h = fits.getheader(fs[0]) if Path(fs[0]).exists() else None
        # Fixed header parameters from the earliest original file, for compact reruns.
        v = {
            "229650439": (0.81592399, 0.9006553275184576),
            "237204346": (1.31863999, 1.2629088651099813),
            "317597583": (0.83121198, 0.9506984483046574),
        }
        R, M = v[k]
        if h is not None:
            assert (
                abs(R - h["RADIUS"]) < 1e-7
                and abs(M - (10 ** h["LOGG"] / 27400) * R**2) < 1e-7
            )
        cases.append(
            dict(
                tic=k,
                toi="control",
                train=" ".join(f for f in fs if f not in fs[1::3]),
                test=" ".join(fs[1::3]),
                radius=R,
                mass=M,
                masks="|".join(",".join(map(str, v)) for v in m),
                periods=" ".join(str(v[0]) for v in m),
            )
        )
    return cases


if __name__ == "__main__":
    rows = controls()
    out = []
    for row in rows:
        out.extend(run(row))
    write("training_control109.csv", out)
    evaluate(rows, read("training_control109.csv"), "_control109")
