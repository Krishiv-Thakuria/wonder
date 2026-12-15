"""Compare the trial center and each nearby reference interval to a more distant baseline."""

from beatfetch import path, leg
from beatlist import read, write
from chainflux import masks, np
from collections import defaultdict
import gzip, csv


def photometry(k, exclude, part="test"):
    series = {}
    for q in range(18):
        if leg(q) != part or not path(k, q).exists():
            continue
        with np.load(path(k, q)) as f:
            t, y = f["t"], f["y"].T.astype(float)
        keep = np.ones(len(t), bool)
        for p, e, h in exclude:
            keep &= abs((t - e + p / 2) % p - p / 2) > h
        t, y = t[keep], y[keep]
        if len(t) < 120:
            continue
        series[q] = (t, (y / np.median(y, axis=0) - 1) * 1e6)
    return series


def measure(series, clock, events):
    d = float(clock["width"])
    out = []
    for event in events:
        t0, q = float(event["t"]), int(event["q"])
        t, y = series[q]
        i, j = np.searchsorted(t, [t0 - 3.4 * d, t0 + 3.4 * d])
        u = (t[i:j] - t0) / d
        intervals = [
            (u >= a) & (u < b)
            for a, b in [
                (-3.4, -1.9),
                (-1.7, -0.7),
                (-0.5, 0.5),
                (0.7, 1.7),
                (1.9, 3.4),
            ]
        ]
        counts = [w.sum() for w in intervals]
        if min(counts) < max(3, int(np.ceil(0.5 * d / 0.020434))):
            continue
        far = intervals[0] | intervals[4]
        c, b = np.polyfit(u[far], y[i:j][far], 1)
        detrended = (u[:, None] * c + b) - y[i:j]
        row = dict(q=q, t=t0)
        for label, w in zip(["left", "center", "right"], intervals[1:4]):
            for key, value in zip(["pdc", "sap"], detrended[w].mean(0)):
                row[label + "_" + key] = value
        out.append(row)
    return out


def summarize(data):
    result = {"usable": len(data)}
    for side in ["left", "center", "right"]:
        for col in ["pdc", "sap"]:
            field = side + "_" + col
            z = np.array([float(r[field]) for r in data])
            result[field] = np.mean(z) if len(z) else ""
            result[field + "_se"] = (
                z.std(ddof=1) / np.sqrt(len(z)) if len(z) > 1 else ""
            )
    return result


def key(v):
    return (v["kic"], v["slot"], v["band"], v["sign"])


def run():
    by = defaultdict(list)
    with gzip.open("chainevents.csv.gz", "rt") as f:
        for v in csv.DictReader(f):
            by[key(v)].append(v)
    results = []
    last = None
    for v in read("chaintest.csv"):
        k = v["kic"]
        if k != last:
            series = photometry(k, masks(k))
            last = k
        r = {
            key: v[key]
            for key in [
                "kic",
                "slot",
                "band",
                "sign",
                "period",
                "epoch",
                "width",
                "held_n",
                "held_score",
                "basic",
                "primary_pass",
                "all_pass",
            ]
        }
        results.append(dict(**r, **summarize(measure(series, v, by[key(v)]))))
    write("chainwings.csv", results)


if __name__ == "__main__":
    run()
