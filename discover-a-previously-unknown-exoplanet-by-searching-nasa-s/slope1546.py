"""Does the brightness slope outside eclipse predict apparent timing shifts?"""

from beatlist import read, write
from beatprofile import profiles, known, extract, durations, np, path, leg
from astropy.timeseries import LombScargle
import csv, sys

kic = "5475431"


def measurements(part, fore):
    prof, cycle, phase = profiles(kic, part)
    period, epoch, d = map(float, (fore["period"], fore["epoch"], fore["width"]))
    events = []
    for shift in (0.0, 0.5):
        t, q, v = extract(
            prof,
            durations.index(d),
            dict(fore, epoch=epoch + shift * period),
            cycle,
            phase,
        )
        for tc, qu, val in zip(t, q, v):
            events.append(
                dict(q=qu, trial_offset=shift, t=tc, corrected=val[0], raw=val[1])
            )
    with open("times.tsv") as f:
        table = list(
            csv.DictReader([l for l in f if l[0] != "#" and l.strip()], delimiter="\t")
        )[2:]
    expected = [
        v
        for v in table
        if v["KOI"].strip() == "1546.01"
        and not int(v["Out"])
        and not int(v["Over"])
        and not v["f_O-C"].strip()
    ]
    p, e, h = known(kic)[2][0]
    slopes = []
    allflux = []
    for q in range(18):
        if leg(q) != part or not path(kic, q).exists():
            continue
        with np.load(path(kic, q)) as f:
            t, y = f["t"], f["y"].T.astype(float)
        clean = abs((t - e + p / 2) % p - p / 2) > h
        if sum(clean) < 100:
            continue
        y = (y / np.median(y[clean], axis=0) - 1) * 1e6
        allflux.extend(zip(t[clean], y[clean, 0]))
        for v in expected:
            x0 = float(v["tn"]) + 67
            if x0 < t[0] or x0 > t[-1]:
                continue
            u = e + p * round((x0 - e) / p)
            x = t - u
            side = (abs(x) > 0.1) & (abs(x) < 0.19)
            if min(sum(side & (x > 0)), sum(side & (x < 0))) < 3:
                continue
            slope, level = np.polyfit(x[side], y[side], 1)
            slopes.append(
                dict(
                    q=q,
                    t=u,
                    timing=float(v["O-C"]) + 1440 * (x0 - u),
                    slope=slope[0],
                    raw_slope=slope[1],
                    level=level[0],
                    cycle=cycle,
                )
            )
    t, y = np.array(allflux).T
    frequency, power = LombScargle(t, y).autopower(
        minimum_frequency=0.3, maximum_frequency=5, samples_per_peak=10
    )
    i = power.argmax()
    print(
        "out of eclipse",
        len(t),
        "points",
        1 / frequency[i],
        "days",
        power[i],
        "nominal beat",
        1 / abs(frequency[i] - 1 / p),
    )
    bins = []
    angle = (t - epoch) / period % 1
    for j in range(96):
        use = abs((angle - j / 96 + 0.5) % 1 - 0.5) < 0.5 / 96
        bins.append(dict(phase=j / 96, n=sum(use), median_ppm=np.median(y[use])))
    return events, slopes, bins


def fit(rows, col):
    m = lambda key: np.array([float(r[key]) for r in rows])
    q, t, x, y = m("q"), m("t"), m(col), m("timing")
    pred = np.zeros(len(x))
    null = np.zeros(len(x))
    cor = []
    for i in np.unique(q):
        v = q == i
        a, b = np.polyfit(x[~v], y[~v], 1)
        pred[v] = a * x[v] + b
        null[v] = y[~v].mean()
        cor.append(np.corrcoef(x[v], y[v])[0, 1])
    phase = (t - 800) * 2 * np.pi / float(rows[0]["cycle"])
    A = np.column_stack(
        (np.ones(len(x)), (t - 800) / 750, np.sin(phase), np.cos(phase))
    )
    amp = lambda z: np.linalg.norm(np.linalg.lstsq(A, z, rcond=None)[0][2:])
    print(
        col,
        "n",
        len(y),
        "r",
        np.corrcoef(x, y)[0, 1],
        "quarter range",
        min(cor),
        max(cor),
        "slope",
        np.polyfit(x, y, 1)[0],
    )
    print(
        "rmse",
        np.mean((y - null) ** 2) ** 0.5,
        np.mean((y - pred) ** 2) ** 0.5,
        "cycle amplitude",
        amp(y),
        amp(y - pred),
    )
    for r, p in zip(rows, pred):
        r[col + "_predict"] = p
    return pred


def report(ev, rows):
    for f in (0.0, 0.5):
        a = np.array(
            [
                [float(r[k]) for k in ("corrected", "raw")]
                for r in ev
                if float(r["trial_offset"]) == f
            ]
        )
        print(
            "phase",
            f,
            len(a),
            "both positive",
            int(sum(a.min(axis=1) > 0)),
            a.sum(0) / np.sqrt(len(a)),
        )
    for k in ("slope", "raw_slope", "level"):
        fit(rows, k)


def main():
    if "--offline" in sys.argv:
        ev = read("half1546.csv")
        rows = read("slopes1546.csv")
        report(ev, rows)
        return
    if "--fetch" in sys.argv:
        from beatfetch import run

        run("train", only=kic)
    from beatsweep import scan_one

    forecast = scan_one(kic)[0]
    write("peak1546.csv", [forecast])
    ev, rows, bins = measurements("train", forecast)
    report(ev, rows)
    write("half1546.csv", ev)
    write("slopes1546.csv", rows)
    write("fold1546.csv", bins)


if __name__ == "__main__":
    main()
