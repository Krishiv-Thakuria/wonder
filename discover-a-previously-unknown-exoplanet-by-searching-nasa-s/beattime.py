"""Use the known planet's measured times to set the phase of the search."""

from collections import defaultdict
import numpy as np
import csv, sys, requests
from beatlist import read, write, Path, bands


def fetch(stars):
    names = [r["anchor"][1:].lstrip("0") for r in stars]
    q = {
        "-source": "J/ApJS/225/9/table3",
        "-out.all": "1",
        "-out.max": 50000,
        "KOI": ",".join(names),
    }
    r = requests.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params=q, timeout=100
    )
    r.raise_for_status()
    Path("times.tsv").write_bytes(r.content)


def fit(t, y, err, cycle):
    # Robust linear ephemeris plus a sinusoid. Expression uses BKJD.
    ph = 2 * np.pi * (t - 800) / cycle
    X = np.column_stack((t * 0 + 1, (t - 800) / 750, np.sin(ph), np.cos(ph)))
    err = np.maximum(err, max(0.05, np.median(err) / 2))
    w = 1 / err
    for _ in range(5):
        b = np.linalg.lstsq(w[:, None] * X, w * y, rcond=None)[0]
        r = y - X @ b
        scale = max(1.0, np.median(abs(r / err)) * 1.483)
        w = 1 / err / np.maximum(1.0, abs(r / err) / (3 * scale))
    return np.hypot(*b[2:]), np.arctan2(b[3], b[2]), np.median(abs(r)) * 1.483


def main():
    stars = read("beatstars.csv")
    if "--fetch" in sys.argv:
        fetch(stars)
    masks = {v["name"]: v for v in read("beatmasks.csv")}
    obs = defaultdict(list)
    with open("times.tsv") as g:
        rows = list(
            csv.DictReader([l for l in g if l[0] != "#" and l.strip()], delimiter="\t")
        )[2:]
    for v in rows:
        if int(v["Over"]) or int(v["Out"]) or v["f_O-C"].strip():
            continue
        name = "K" + v["KOI"].strip().zfill(8)
        obs[name].append(
            (float(v["tn"]) + 67, float(v["O-C"]), float(v["e_O-C"]), int(v["N"]))
        )
    out = []
    scan = []
    for s in stars:
        v = s["anchor"]
        t, y, err, num = np.array(obs[v]).T
        assert len(t) >= 8, (v, len(t))
        cycle = float(s["cycle"])
        a, phase, scatter = fit(t, y, err, cycle)
        mask = masks[v]
        p = float(mask["p"])
        off = (t + y / 1440 - float(mask["t"]) + p / 2) % p - p / 2
        mean_p, expected = np.polyfit(num, t, 1)
        assert np.max(abs(t - mean_p * num - expected)) < 0.00001
        new_off = (t + y / 1440 - expected + mean_p / 2) % mean_p - mean_p / 2
        half = max(float(mask["half"]), max(abs(new_off)) + float(mask["half"]) * 0.6)
        for band in bands(mean_p, cycle, float(s["unc"])):
            scan.append(dict(kic=s["kic"], anchor=v, **band))
        out.append(
            dict(
                kic=s["kic"],
                anchor=v,
                n=len(t),
                cycle=cycle,
                amp=a,
                phase=phase,
                scatter=scatter,
                outside=int(np.sum(abs(off) > float(mask["half"]))),
                mean_p=mean_p,
                expected=expected,
                half=half,
                max_minutes=max(abs(off)) * 1440,
            )
        )
    write("beatphases.csv", out)
    write("beatscan.csv", scan)
    print(
        len(out),
        "anchors,",
        sum(v["n"] for v in out),
        "times,",
        sum(v["outside"] for v in out),
        "centers outside masks",
    )


if __name__ == "__main__":
    main()
