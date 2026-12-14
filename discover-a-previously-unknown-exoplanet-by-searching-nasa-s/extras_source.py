"""Test TOI-1630 and brightening-field apertures, with nearby binary control."""

from extended import inputs, split, eligible, Path, product
from motion import np, fits, WCS, measure, loadfile
from gaia_eb import region
from measure import write
import time, sys

config = {
    "317597583": (4.573769339939406, 1957.5759152766443, 0.07),
    "293954617": (2.8136625289117365, 2419.9573527807856, 0.105),
}


def points(k):
    r = next(x for x in eligible if x.startswith(k + "\t"))
    return sorted(sum(split(r), [])), inputs(r)[1]


def reference():
    for k, (p, e, d) in config.items():
        fs, masks = points(k)
        product(fs[0])
        a = fits.getheader(fs[0])
        x, y = a["RA_OBJ"], a["DEC_OBJ"]
        try:
            for q in region(x, y):
                print(
                    k,
                    q["Source"],
                    1 / float(q["Freq"]),
                    q["RA_ICRS"],
                    q["DE_ICRS"],
                    flush=True,
                )
        except Exception as ex:
            print(k, str(ex)[:160], flush=True)
        time.sleep(2)


def fetch():
    for k in config:
        fs, masks = points(k)
        for f in fs:
            name = f.replace("_lc.fits", "_tp.fits")
            print(product(name), flush=True)


def local():
    out = []
    for k, (p, e, d) in config.items():
        fs, masks = points(k)
        a = []
        for f in fs:
            product(f)
            s, y = loadfile(f)
            for pp, ee, h in masks:
                y = y[abs((y[:, 0] - ee + pp / 2) % pp - pp / 2) > max(0.10, h / 24)]
            a.append((s, y))
        for label, shift in [("primary", 0), ("half", p / 2), ("later", 0.12)]:
            rows = []
            for s, z in a:
                for v in measure(z, p, e + shift, d):
                    n, raw, cor, x, y = v
                    rows.append(v)
                    out.append(
                        dict(
                            tic=k,
                            phase=label,
                            sector=s,
                            cycle=int(n),
                            raw=raw,
                            corrected=cor,
                            east=x,
                            north=y,
                        )
                    )
            u = np.array(rows)
            for q in (
                [u, u[u[:, 0] % 2 == 0], u[u[:, 0] % 2 == 1]]
                if label == "primary"
                else [u]
            ):
                print(
                    k,
                    label,
                    len(q),
                    np.round(q[:, 1:].mean(0), 2),
                    np.round(q[:, 1:].std(0, ddof=1) / np.sqrt(len(q)), 2),
                    flush=True,
                )
    write("extras_source.csv", out)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    elif "--catalog" in sys.argv:
        reference()
    else:
        local()
