"""Resolved Pan-STARRS checks of the two 2011 visits at the TOI-6257 neighbor."""

import sys
from hashlib import sha256

from astropy.time import Time

from pairtiming import extrapolate, shapes
from ps1fit import measure, reference
from warps import base, fetch, filename, folder, np, rows, write


def selected():
    r = [
        v
        for v in rows(base / "warplist.csv")
        if v["toi"] == "6257" and v["band"] == "y"
    ]
    assert len(r) == 28
    return r


def acquire():
    folder.mkdir(exist_ok=True)
    ref = reference("6257")
    for r in selected():
        fetch(r)
    return ref


def phot():
    ref = reference("6257")
    out, stars = [], []
    for v in selected():
        f = filename(v)
        meta, records = measure(v, ref)
        meta.update(sha256=sha256(f.read_bytes()).hexdigest())
        out.append(meta)
        stars += records
        print(v["start"], meta["finite"], meta["target"], len(records), flush=True)
    write("pairps1meta.csv", out)
    write("pairps1stars.csv", stars)


def ratios(visible):
    comp = {}
    for x in visible:
        if x["target"] == "0" and float(x["sn"]) > 20:
            comp.setdefault(x["name"], {})[x["source"]] = x
    detections = [v for v in visible if v["target"] == "1"]

    def compare(x, y):
        result = {}
        a = comp.get(x["name"], {})
        b = comp.get(y["name"], {})
        shared = sorted(a.keys() & b.keys())
        if len(shared) < 3:
            return
        for k in ("plane", "quad", "ap"):
            f = np.array([float(a[j][k]) / float(b[j][k]) for j in shared])
            if min(f) <= 0:
                return
            med = np.median(f)
            result[k] = 1 - float(x[k]) / float(y[k]) / med
            if k == "quad":
                result["comparison_scatter"] = np.median(abs(f - med)) / med * 1.4826
        return dict(n=len(shared), **result)

    comparisons = []
    for x in detections:
        for y in detections:
            if abs(float(y["mjd"]) - float(x["mjd"])) < 0.5:
                continue
            z = compare(x, y)
            if z:
                comparisons.append(
                    dict(
                        name=x["name"],
                        mjd=x["mjd"],
                        reference=y["name"],
                        other_mjd=y["mjd"],
                        **z,
                    )
                )
    return comparisons


def analyze():
    meta = rows("pairps1meta.csv")
    assert len(meta) == 28
    photometry = rows("pairps1stars.csv")
    diff = ratios(photometry)
    clocks = [
        max(
            [r for r in shapes() if int(r["col"]) == c],
            key=lambda r: float(r["train_gain"]),
        )
        for c in (0, 1)
    ]
    table = []
    for r in meta:
        t = float(r["btjd"])
        m = float(r["mjd"])
        v = [
            s
            for s in diff
            if s["name"] == r["name"] and not 55699 < float(s["other_mjd"]) < 55700
        ]
        predictions = [
            extrapolate(t, k, float(k["t0"]), float(k["drift"])) for k in clocks
        ]
        cases = sorted({int(float(s["other_mjd"])) for s in v})

        def median(k):
            if not cases:
                return ""
            return round(
                100
                * np.median(
                    [
                        np.median(
                            [float(u[k]) for u in v if int(float(u["other_mjd"])) == z]
                        )
                        for z in cases
                    ]
                ),
                3,
            )

        a, b = predictions
        table.append(
            dict(
                name=r["name"],
                mjd=m,
                utc=Time(m, format="mjd", scale="tai").utc.isot[:19],
                cycle=a[0],
                hours_corr=a[1],
                hours_raw=b[1],
                predicted_corr=a[2],
                predicted_raw=b[2],
                measured=int(r["target"]),
                controls=len(v),
                nights=len(cases),
                plane=median("plane"),
                quad=median("quad"),
                ap=median("ap"),
            )
        )
    write("pairps1ratios.csv", diff)
    write("pairps1.csv", table)
    print(
        "usable",
        sum(r["measured"] for r in table),
        "exposures",
        len(set(int(r["mjd"]) for r in table if r["measured"])),
        "nights",
    )
    for r in table:
        if r["nights"] or r["predicted_corr"] > 0:
            print(r["mjd"], r["nights"], r["plane"], r["quad"], r["ap"])
    print("catalog comparison")
    entries = [
        r
        for r in rows(base / "ps1checks.csv")
        if r["toi"] == "6257" and r["order"] == "1" and r["band"] == "y"
    ]
    controls = [
        float(r["flux"]) for r in entries if not 55699 < float(r["mjd"]) < 55700
    ]
    assert len(entries) == 7 and len(controls) == 5
    for r in entries:
        if 55699 < float(r["mjd"]) < 55700:
            print(r["mjd"], 100 * (1 - float(r["flux"]) / np.median(controls)))


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        acquire()
    if "--measure" in sys.argv:
        phot()
    analyze()
