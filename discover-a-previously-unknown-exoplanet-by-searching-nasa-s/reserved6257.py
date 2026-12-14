"""Measure only dates outside the existing two-minute search. Preserve all selected windows."""

from extras54 import get, check, fits, np, write, requests, Path
from extended import split, eligible, inputs
from tpf1438 import names
from transit1438 import known
from rv1438 import P, E
import csv


def targets():
    k = "237204346"
    first = next(
        x
        for x in csv.DictReader(Path(__file__).with_name("grid54.csv").open())
        if x["tic"] == k and x["rank"] == "1" and x["sign"] == "1"
    )
    p, e, d = [float(first[a]) for a in ("period", "epoch", "width")]
    r = next(x for x in eligible if x.startswith(k + "\t"))
    opts = [14, 16, 17, 20, 21, 23, 26, 40, 41, 47, 48, 49, 50, 51, 52, 53, 54, 75]
    yield k, opts, sum(split(r), []), inputs(r)[1], p, e, d
    yield "229650439", [82], names(), [(a, b, 2.4) for a, b in known], P, E, 0.07


def evaluate(k, opts, fs, masks, p, e, d):
    assert not set(opts).intersection(int(f.split("-")[1][1:]) for f in fs)
    obs = []
    for s in opts:
        try:
            f = get(int(k), s)
        except requests.RequestException as ex:
            print(k, s, str(ex)[:90], flush=True)
            continue
        a = fits.getdata(f, 1)
        t = a["TIME"].astype(float)
        corr = "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX"
        for label, field in [("corr", corr), ("raw", "SAP_FLUX")]:
            y = a[field].astype(float)
            ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
            for per, ep, h in masks:
                ok &= abs((t - ep + per / 2) % per - per / 2) > max(0.1, h / 24)
            if sum(ok) < 50:
                continue
            v = 1e6 * (y[ok] / np.median(y[ok]) - 1.0)
            for j in range(100):
                z = check(t[ok], v, p, e + p * j / 100, d)
                if j == 0:
                    print(k, s, field, z[:, 1].round(2), flush=True)
                for n, dep in z:
                    obs.append(
                        dict(
                            tic=k,
                            sector=s,
                            product=label,
                            column=field,
                            offset=j,
                            cycle=int(n),
                            depth=dep,
                        )
                    )
    return obs


def summarize(rows):
    summary = []
    for k in sorted(set(r["tic"] for r in rows)):
        for label in ["corr", "raw"]:
            arr = []
            for j in range(100):
                z = [
                    r
                    for r in rows
                    if r["tic"] == k and r["product"] == label and int(r["offset"]) == j
                ]
                x = np.array([float(r["depth"]) for r in z])
                if len(x) < 3:
                    continue
                drop = (x.sum() - x.max()) / (len(x) - 1)
                err = x.std(ddof=1) / np.sqrt(len(x))
                arr.append(
                    dict(
                        tic=k,
                        product=label,
                        offset=j,
                        n=len(x),
                        nsector=len(set(r["sector"] for r in z)),
                        positive=sum(x > 0),
                        mean=x.mean(),
                        stderr=err,
                        drop=drop,
                        score=drop / err,
                    )
                )
            if arr and arr[0]["offset"] == 0:
                print(
                    arr[0],
                    "rank",
                    1 + sum(q["score"] > arr[0]["score"] for q in arr),
                    "/",
                    len(arr),
                )
            summary.extend(arr)
    return summary


if __name__ == "__main__":
    obs = []
    for params in targets():
        obs.extend(evaluate(*params))
    if obs:
        write("dates6257.csv", [r for r in obs if r["offset"] == 0])
        out = summarize(obs)
        if out:
            write("control6257.csv", out)
