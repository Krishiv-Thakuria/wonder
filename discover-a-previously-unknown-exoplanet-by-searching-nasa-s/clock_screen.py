"""Use committed event depths and camera coverage to audit the matched clocks."""

from clock_sky import targets
from match_clocks import base, table, write
import numpy as np
from astropy.coordinates import SkyCoord
from collections import defaultdict


def sample(tag):
    if tag == "1438":
        a = next(table(base / "physical1438.csv"))
        p, e, d = float(a["period"]), float(a["btjd400"]), float(a["hours"])
        rows = [
            (
                int(r["cycle"]) - 400,
                int(r["sector"]),
                float(r["corrected"]),
                float(r["raw"]),
            )
            for r in table(base / "event1438.csv")
        ]
    else:
        a = next(table(base / "model6257.csv"))
        p, e, d = float(a["period"]), float(a["btjd80"]), float(a["duration"])
        data = defaultdict(dict)
        for r in table(base / "guard6257.csv"):
            if float(r["phase"]) == 0:
                data[int(r["cycle"]) - 80, int(r["sector"])][r["series"]] = float(
                    r["depth"]
                )
        rows = [(n, s, v["corr"], v["raw"]) for (n, s), v in sorted(data.items())]
    n, sectors, corrected, raw = np.array(rows).T
    return e + p * n, sectors, d, corrected, raw


def compare():
    data = defaultdict(lambda: defaultdict(set))
    coords = {}
    for r in table("foot_clocks.csv"):
        k = r["tic"]
        coords[k] = SkyCoord(float(r["ra"]), float(r["dec"]), unit="deg")
        data[k][int(r["sector"])].add((int(r["camera"]), int(r["ccd"])))
    matches = list(table("matched_clocks.csv"))
    out = []
    for tag, primary in targets.items():
        t, sec, d, corr, raw = sample(tag)
        assert all(data[primary][s] for s in sec)
        series = defaultdict(list)
        for row in matches:
            if row["field"] == tag and int(row["compatible"]):
                series[row["tic"]].append(row)
        total = np.zeros((4, len(t)), bool)
        for k in sorted(series) + ["any"]:
            if k != "any":
                # Conservative union of all catalog timing solutions for each possible contaminant.
                coincident = np.zeros(len(t), bool)
                for r in series[k]:
                    p, e, w = map(float, (r["period"], r["epoch"], r["hours"]))
                    coincident |= (
                        abs((t - e + p / 2) % p - p / 2) * 24 < 0.5 * (w + d) + 0.5
                    )
                same_camera = np.array(
                    [
                        any(a[0] == b[0] for a in data[primary][s] for b in data[k][s])
                        for s in sec
                    ]
                )
                same_detector = np.array(
                    [bool(data[primary][s] & data[k][s]) for s in sec]
                )
                masks = np.array(
                    [coincident, same_camera, same_detector, coincident & same_camera]
                )
                total |= masks
                dist = coords[primary].separation(coords[k]).deg
            else:
                masks = total
                dist = ""
            for rule, bad in zip(
                ["timing", "camera", "detector", "timing_camera"], masks
            ):
                v = corr[~bad]
                w = raw[~bad]
                out.append(
                    dict(
                        field=tag,
                        tic=k,
                        angle_deg=dist,
                        rule=rule,
                        total=len(t),
                        removed=sum(bad),
                        remaining=len(v),
                        positive=sum(v > 0),
                        corr=v.mean() if len(v) else "",
                        corr_se=v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else "",
                        raw=w.mean() if len(w) else "",
                        raw_se=w.std(ddof=1) / np.sqrt(len(w)) if len(w) > 1 else "",
                    )
                )
            print(tag, k, round(dist, 2) if dist else "", masks.sum(axis=1), flush=True)
    write("screen_clocks.csv", out)


if __name__ == "__main__":
    compare()
