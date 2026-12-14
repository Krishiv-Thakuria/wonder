"""Do historical TESS observations match the first two masked-host predictions?"""

from companions import prepare, np, Path, test
from motion import loadfile, measure, summary
import csv

base = Path(__file__).parent


def inputs(k, files):
    line = next(
        r
        for r in (base / "additional.tsv").read_text().splitlines()
        if r.split()[0] == k
    )
    masks = []
    for z in line.split()[1].split("|"):
        u, v, h = map(float, z.split(","))
        masks.append([u, v - 2457000, h])
    clean = []
    for f in files:
        _, x = loadfile(f)
        ok = np.ones(len(x), bool)
        for u, v, h in masks:
            ok &= abs((x[:, 0] - v + u / 2) % u - u / 2) > max(0.06, 0.9 * h / 24)
        clean.append(x[ok])
    return np.hstack([prepare(f, masks) for f in files]), clean


def frozen(k):
    return next(
        r
        for r in csv.DictReader(open(base / "companions32.csv"))
        if r["tic"] == k and r["sign"] == "1"
    )


def run(k, files):
    r = frozen(k)
    p, e, d = [float(r[z]) for z in ["period", "epoch", "width"]]
    a, raw = inputs(k, files)
    print(k, "files", len(files), "period", p, flush=True)
    print("frozen", np.round(test(a, p, e, d, 1), 3))
    out = []
    for x in raw:
        z = measure(x, p, e, d)
        if z.size:
            out.extend(z)
    if out:
        print("raw,corrected,centroid")
        summary(np.array(out))
    # Diagnostic timing scan. A uniform 0.1 d relative drift by the oldest observations.
    delta = 0.1 * p / (e - a[0].min())
    for dp in [-delta, -delta / 2, delta / 2, delta]:
        print("period change", round(dp, 6), np.round(test(a, p + dp, e, d, 1), 2))


if __name__ == "__main__":
    import sys

    for k in sys.argv[1:] or ["441739020", "219776325"]:
        names = sorted(
            f.name
            for f in Path(".").glob("tess*0" + k + "-*lc.fits")
            if int(f.name.split("-")[1][1:]) <= 60
        )
        if names:
            run(k, names)
