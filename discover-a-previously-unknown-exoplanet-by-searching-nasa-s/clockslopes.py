"""Can out-of-transit brightness gradients predict measured shifts in other quarters?"""

from beatprofile import known, leg, path, np
from beatlist import read, write, Path
from collections import defaultdict
from scipy.stats import rankdata
import csv, sys


def timing():
    with open("times.tsv") as f:
        rows = list(
            csv.DictReader([l for l in f if l.strip() and l[0] != "#"], delimiter="\t")
        )[2:]
    obs = defaultdict(list)
    for v in rows:
        if int(v["Out"]) or int(v["Over"]) or v["f_O-C"].strip():
            continue
        obs["K" + v["KOI"].strip().zfill(8)].append(
            (float(v["tn"]) + 67, float(v["O-C"]))
        )
    return obs


def measure(v, obs, part="train"):
    k = v["kic"]
    phase = next(s for s in read("beatphases.csv") if s["kic"] == k)
    p, h = float(phase["mean_p"]), float(phase["half"])
    c, _, masks = known(k)
    d = max(0.1, h)
    out = []
    for q in range(18):
        if leg(q) != part or not path(k, q).exists():
            continue
        with np.load(path(k, q)) as f:
            t = f["t"]
            y = f["y"].T.astype(float)
        if len(t) < 120:
            continue
        ok = np.ones(len(t), bool)
        for P, E, H in masks:
            ok &= abs((t - E + P / 2) % P - P / 2) > H
        if ok.sum() < 120:
            continue
        y = (y / np.median(y[ok], axis=0) - 1) * 1e6
        t, y = t[ok], y[ok]
        for tc, delta in obs[v["anchor"]]:
            if not t[0] < tc < t[-1]:
                continue
            x = t - tc
            ind = (abs(x) > d) & (abs(x) < min(1.9 * d, 0.45 * p))
            if min(sum((x < 0) & ind), sum((x >= 0) & ind)) < 3:
                continue
            slope, level = np.polyfit(x[ind], y[ind], 1)
            out.append(
                dict(
                    kic=k,
                    q=q,
                    t=tc,
                    oc=delta,
                    slope=slope[0],
                    raw=slope[1],
                    level=level[0],
                    inner=d,
                )
            )
    return out


def predict(rows, period):
    a = lambda k: np.array([float(v[k]) for v in rows])
    q, t, y = a("q"), a("t"), a("oc")
    ph = 2 * np.pi * (t - 800) / period
    design = np.column_stack((np.ones(len(t)), (t - 800) / 750, np.sin(ph), np.cos(ph)))
    amp = lambda z: np.linalg.norm(np.linalg.lstsq(design, z, rcond=None)[0][2:])
    res = {"amp": amp(y)}
    for col in ["slope", "raw", "level"]:
        x = a(col)
        est = np.zeros(len(x))
        null = np.zeros(len(x))
        for i in np.unique(q):
            train = q != i
            b, c = np.polyfit(x[train], y[train], 1)
            est[~train] = b * x[~train] + c
            null[~train] = np.mean(y[train])
        res[col + "_gain"] = 1 - np.sum((y - est) ** 2) / np.sum((y - null) ** 2)
        res[col + "_rank"] = np.corrcoef(rankdata(x), rankdata(y))[0, 1]
        res[col + "_amp"] = amp(y - est)
    return res


def report(stars, data):
    groups = defaultdict(list)
    for v in data:
        groups[v["kic"]].append(v)
    results = []
    for s in stars:
        k = s["kic"]
        rows = groups[k]
        n = len(rows)
        nq = len(set(r["q"] for r in rows))
        if n < 20 or nq < 5:
            continue
        results.append(
            dict(
                kic=k,
                anchor=s["anchor"],
                control=int(bool(s["hidden"])),
                n=n,
                nq=nq,
                **predict(rows, float(s["cycle"])),
            )
        )
    print(
        len(data),
        "measurements",
        len(results),
        "eligible",
        sum(r["control"] for r in results),
        "controls",
    )
    print(
        "positive gain in both",
        sum(min(r["slope_gain"], r["raw_gain"]) > 0 for r in results),
    )
    for r in sorted(results, key=lambda v: -min(v["slope_gain"], v["raw_gain"]))[:7]:
        print(
            r["anchor"],
            r["n"],
            r["control"],
            [
                round(float(r[q]), 3)
                for q in [
                    "slope_gain",
                    "raw_gain",
                    "level_gain",
                    "slope_rank",
                    "amp",
                    "slope_amp",
                ]
            ],
        )
    write("clockslopes.csv", results)


if __name__ == "__main__":
    stars = read("beatstars.csv")
    if "--offline" in sys.argv:
        data = read("clockwings.csv")
    else:
        obs = timing()
        if "--partial" in sys.argv:
            stars = [
                s for s in stars if (Path("beatpool") / (s["kic"] + ".csv")).exists()
            ]
        else:
            assert len(read("beatfiles_train.csv")) >= 700
        data = []
        for s in stars:
            data.extend(measure(s, obs))
        write("clockwings.csv", data)
    report(stars, data)
