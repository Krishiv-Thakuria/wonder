"""Apply the TOI-1430 residual-sky control at earlier published clocks for other leads."""

from aperture54 import measure, np, write, points, Path, sys
from tpf1438 import names
from rv1438 import P, E
from broad_hosts import stars, files
from rapidhost import inputs
import csv


def setup(tag):
    if tag == "1438":
        k = "229650439"
        line = next(r for r in stars if r.startswith(k + "\t"))
        return k, names(), (P, E, 0.07), inputs(line)[1]
    if tag == "6257":
        k = "237204346"
        fs, masks = points(k)
        h = next(csv.DictReader(Path(__file__).with_name("model6257.csv").open()))
        return (
            k,
            [v.replace("_lc.fits", "_tp.fits") for v in fs],
            (float(h["period"]), float(h["btjd80"]), float(h["duration"]) / 24),
            masks,
        )
    raise ValueError(tag)


def summary(rows):
    out = []
    for label in ["primary", "half", "later", "known", "known2"]:
        a = [r for r in rows if r["label"] == label]
        if len(a) < 3:
            continue
        v = dict(label=label, n=len(a), sectors=len(set(r["sector"] for r in a)))
        for key in [
            "wide",
            "faint",
            "core_ppm",
            "wide_ppm",
            "core_diff_ppm",
            "wide_diff_ppm",
        ]:
            x = np.array([r[key] for r in a])
            v[key] = x.mean()
            v[key + "_err"] = x.std(ddof=1) / np.sqrt(len(x))
        out.append(v)
        print(
            label,
            len(a),
            *[
                f"{v[c]:.3f} ± {v[c + '_err']:.3f}"
                for c in ["wide", "faint", "wide_ppm", "wide_diff_ppm"]
            ],
            flush=True,
        )
    return out


if __name__ == "__main__":
    tag = sys.argv[1]
    k, fs, clock, masks = setup(tag)
    rows = []
    for f in sorted(fs):
        if "--partial" in sys.argv and not Path(f).exists():
            continue
        rows.extend(measure(k, f, clock, masks))
    write("outer_events" + tag + ".csv", rows)
    write("outer" + tag + ".csv", summary(rows))
