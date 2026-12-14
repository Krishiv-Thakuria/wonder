"""Measure how much apparent eclipse depth is predicted by waves outside the dips."""

import csv, sys
from pathlib import Path
from motion import np, measure, loadfile
from astropy.timeseries import LombScargle
from measure import write

base = Path(__file__).parent
old = (base / "oldfiles.txt").read_text().splitlines()
recent = {
    r.split()[0]: r.split()[-1].split(",")
    for r in (base / "batch.tsv").read_text().splitlines()
}


def model(a, p, e, d):
    t, _, y = a[:, :3].T
    ix = (abs((t - e + p / 2) % p - p / 2) > 0.75 * d) & (
        abs(y) < 7 * np.median(abs(y))
    )
    # Fit the best orbital harmonic in each sector. Require high out-of-window power.
    f = np.arange(1, min(101, 1 + int(p * 50))) / p
    L = LombScargle(t[ix], y[ix])
    scores = L.power(f, method="cython") * sum(ix)
    j = scores.argmax()
    b = a.copy()
    if scores[j] > 40:
        C = L.model(t, f[j])
        b[:, 1:3] -= C[:, None]
    return j + 1, round(scores[j], 2), measure(b, p, e, d)


def test(r):
    k = r["tic"]
    p, e, d = [float(r[x]) for x in ("period", "epoch", "width")]
    files = [
        str(Path("prior") / n) for n in old if int(n.split("-")[2]) == int(k)
    ] + recent[k]
    harmonics = []
    data = []
    for f in files:
        s, a = loadfile(f)
        peak, power, z = model(a, p, e, d)
        if z.size:
            data.extend(z)
        if power > 40:
            harmonics.append(f"{s}:{peak}:{power:.1f}")
    v = np.array(data)[:, 2] * float(r["sign"])
    r.update(
        harmonics="|".join(harmonics),
        after_ppm=v.mean(),
        after_score=v.mean() * np.sqrt(len(v)) / v.std(ddof=1),
    )
    return r


if __name__ == "__main__":
    rows = [
        test(r) for r in csv.DictReader(open(sys.argv[1])) if float(r["priority"]) > 2.5
    ]
    if rows:
        write("waves" + sys.argv[1], rows)
    for r in rows:
        print(
            r["tic"],
            r["sign"],
            round(float(r["corrected"]), 1),
            round(r["after_ppm"], 1),
            round(r["after_score"], 2),
            r["harmonics"][:95],
        )
