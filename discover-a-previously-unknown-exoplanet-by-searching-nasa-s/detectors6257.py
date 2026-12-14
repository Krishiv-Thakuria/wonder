"""Compare simultaneous light curves on the same sensor as TIC 237204346."""

from motion import fits, measure, loadfile, np
from pixels6257 import fs, clocks, masks
from measure import write
from companions import product
from pathlib import Path
import sys, csv

target = 237204346
index = Path(__file__).with_name("detectors6257.txt")


def select():
    sample = {f.split("-")[1]: fits.getheader(f) for f in fs}
    files = []
    for f in sorted(Path().glob("tess*-s*-*lc.fits")):
        sec = f.name.split("-")[1]
        if sec not in sample:
            continue
        a = sample[sec]
        h = fits.getheader(f)
        if (
            all(a[k] == h[k] for k in ["CAMERA", "CCD"])
            and abs(h["TESSMAG"] - a["TESSMAG"]) < 1.5
        ):
            files.append(f.name)
    Path(index.name).write_text("\n".join(files) + "\n")
    return files


def sample(files):
    p, e, d = clocks["signal"]
    rows = []
    for f in sorted(fs):
        ref = fits.getdata(product(f), 1)
        s = f.split("-")[1]
        for name in files:
            if name.split("-")[1] != s:
                continue
            product(name)
            sec, y = loadfile(name)
            b = fits.getdata(name, 1)
            tic = int(name.split("-")[2])
            ok = np.isfinite(b["TIME"])
            times = b["TIME"][ok]
            idx = np.searchsorted(times, y[:, 0])
            assert np.array_equal(times[idx], y[:, 0])
            ids = b["CADENCENO"][ok][idx]
            keep = np.isin(ids, ref["CADENCENO"])
            y = y[keep]
            y[:, 0] = ref["TIME"][np.searchsorted(ref["CADENCENO"], ids[keep])]
            y = y[np.isfinite(y[:, 0])]
            for per, ep, h in masks:
                y = y[abs((y[:, 0] - ep + per / 2) % per - per / 2) > max(0.1, h / 24)]
            for label, phase in [("signal", 0), ("half", 0.5)]:
                for cycle, raw, corrected, east, north in measure(
                    y, p, e + p * phase, d
                ):
                    rows.append(
                        dict(
                            tic=tic,
                            sector=sec,
                            cycle=80 + int(cycle),
                            label=label,
                            raw=raw,
                            corrected=corrected,
                            east_mas=east,
                            north_mas=north,
                        )
                    )
        print(s, len(rows), flush=True)
    write("simultaneous6257.csv", rows)


def summarize():
    rows = list(csv.DictReader(open("simultaneous6257.csv")))
    print(len(set(r["tic"] for r in rows)) - 1, "comparison stars")
    out = []
    for label in ["signal", "half"]:
        group = {}
        for r in rows:
            if r["label"] != label:
                continue
            key = (int(r["sector"]), int(r["cycle"]))
            tic = int(r["tic"])
            v = group.setdefault(key, {})
            assert tic not in v
            v[tic] = [
                float(r[q]) for q in ("raw", "corrected", "east_mas", "north_mas")
            ]
        for threshold in [1, 3, 5]:
            pairs = [
                (k, v) for k, v in group.items() if target in v and len(v) > threshold
            ]
            if len(pairs) < 3:
                continue
            sec = np.array([k[0] for k, v in pairs])
            a = np.array([v[target] for k, v in pairs])
            b = np.array(
                [np.median([v[k] for k in v if k != target], axis=0) for _, v in pairs]
            )
            for tag, values in [("target", a), ("controls", b), ("difference", a - b)]:
                # Standard error allowing arbitrary correlation between events in each sector.
                ids = np.unique(sec)
                sums = np.array(
                    [(values[sec == s] - values.mean(0)).sum(0) for s in ids]
                )
                se = np.sqrt((sums**2).sum(0) * len(ids) / (len(ids) - 1)) / len(values)
                keep = np.array([values[sec != s].mean(0) for s in ids])
                for col, q in enumerate(["raw", "corrected", "east_mas", "north_mas"]):
                    v = values[:, col]
                    out.append(
                        dict(
                            label=label,
                            n_control=threshold,
                            events=len(v),
                            sectors=len(ids),
                            sample=tag,
                            quantity=q,
                            mean=v.mean(),
                            se=se[col],
                            median=np.median(v),
                            positive=sum(v > 0),
                            omit_min=keep[:, col].min(),
                            omit_max=keep[:, col].max(),
                        )
                    )
    write("controltest6257.csv", out)
    for row in out:
        if row["quantity"] in ("raw", "corrected") and (
            row["n_control"] == 3 or row["sample"] == "difference"
        ):
            print(
                *list(row.values())[:6],
                *[round(float(v), 1) for v in list(row.values())[6:]],
            )


def sensitivity():
    table = list(csv.DictReader(open("simultaneous6257.csv")))
    data = {}
    for r in table:
        if r["label"] == "signal":
            key = (r["sector"], r["cycle"])
            data.setdefault(key, {})[int(r["tic"])] = np.array(
                [float(r[q]) for q in ("raw", "corrected")]
            )
    pairs = [v for v in data.values() if target in v and len(v) >= 4]
    choices = set.union(*(set(v) for v in pairs)) - {target}
    rows = []
    for omit in sorted(choices):
        z = np.array(
            [
                v[target]
                - np.median([v[k] for k in v if k not in (target, omit)], axis=0)
                for v in pairs
            ]
        )
        rows.append(
            dict(
                omit=omit,
                affected=sum(omit in v for v in pairs),
                n=len(pairs),
                raw=z[:, 0].mean(),
                corrected=z[:, 1].mean(),
            )
        )
    write("omit6257.csv", rows)
    for col in ("raw", "corrected"):
        a = [v[col] for v in rows]
        print(col, len(a), min(a), max(a))


if __name__ == "__main__":
    if "--offline" not in sys.argv:
        sample(select() if "--index" in sys.argv else index.read_text().splitlines())
    summarize()
    sensitivity()
