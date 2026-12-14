"""Aperture size and position tests for two overlapping-survey signals."""

from extras_source import points, config, Path, np, fits, write
from pixels1438 import field
import sys


def extract(k):
    p, e, d = config[k]
    fs, masks = points(k)
    clocks = dict(primary=(p, e, d), half=(p, e + p / 2, d), later=(p, e + 0.12, d))
    for i, (per, epoch, h) in enumerate(masks):
        clocks["known" + str(i)] = (per, epoch, h / 24)
    rows = []
    for f in fs:
        f = f.replace("_lc.fits", "_tp.fits")
        if "--partial" in sys.argv and not Path(f).exists():
            continue
        a = fits.getheader(f)
        xy = (a["RA_OBJ"], a["DEC_OBJ"])
        rows.extend(
            field(
                f,
                positions=xy,
                clocks=clocks,
                masked=[v for v in clocks if v.startswith("known")],
            )
        )
    if not rows:
        return
    write("pixels" + k + ".csv", rows)
    for label in clocks:
        b = [r for r in rows if r["label"] == label]
        if len(b) < 5:
            continue
        x = np.array(
            [[v[c] for c in ("pipeline", "core", "mid", "wide", "outer")] for v in b]
        )
        pos = [
            sum(v[c] for v in b) / sum(v["wide"] for v in b)
            for c in ("east48", "north48")
        ]
        print(
            k,
            label,
            len(x),
            np.round(x.mean(0), 1),
            np.round(x.std(0, ddof=1) / np.sqrt(len(x)), 1),
            np.round(pos, 1),
            flush=True,
        )


if __name__ == "__main__":
    for k in config:
        extract(k)
