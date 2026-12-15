"""Reduce additional public instruments onto nights separated from both CLS series.
Default only checks dates and errors. --measure also reads velocities.
"""

import sys
from collections import defaultdict
from hashlib import sha256

from legdace import base
from legorbit import Path, groups, np, read, write


def eligible(r):
    # Product names, unit labels and extraction types from DACE.
    i = r["instrument_name"]
    if i.startswith(("HARPS", "ESPRESSO", "CORALIE")):
        return (
            r["source_product_file_ext"] == "POSTDRS_A"
            and r["rv_extraction_method"] == "CCF"
        )
    return (
        i.startswith(("SOPHIE", "ELODIE", "UCLES", "CARMENES", "PFS", "NEID", "HPF"))
        and r["source_product_file_ext"] == "PUB"
    )


def nights(name, blocked, measure):
    path = Path("instruments") / (name + ".csv")
    if not path.exists():
        return [], 0
    data = defaultdict(dict)
    for r in read(path):
        if not eligible(r) or not r["rjd"] or not r["rv_err"]:
            continue
        e = float(r["rv_err"])
        if not 0 < e < 20:
            continue
        t = float(r["rjd"]) - 55000
        assert -23000 < t < 10000
        d = int(t + 2455000.5)
        if d in blocked:
            continue
        key = (r["instrument_name"], r["ins_mode"], r["pub_reference"])
        y = float(r["rv"]) if measure and r["rv"] else 0.0
        if measure and (not r["rv"] or not np.isfinite(y)):
            continue
        # Keep only the most precise report of one instrument exposure.
        tag = (r["instrument_name"], round(t * 86400))
        day = data[d]
        if tag not in day or day[tag][0] > e:
            day[tag] = (e, t, y, key)
    group = defaultdict(list)
    for d, day in sorted(data.items()):
        by = defaultdict(list)
        for e, t, y, key in day.values():
            by[key].append((t, e, y))
        for key, obs in by.items():
            t, e, y = np.array(obs).T
            w = 1 / e**2
            group[key].append(
                dict(
                    name=name,
                    day=d,
                    n=len(e),
                    t=np.average(t, weights=w),
                    err=w.sum() ** -0.5,
                    **(dict(rv=np.average(y, weights=w)) if measure else {}),
                )
            )
    result = []
    for i, key in enumerate(sorted(group)):
        rows = group[key]
        if len(rows) < 6:
            continue
        for v in rows:
            result.append(
                dict(**v, channel=i, instrument=key[0], mode=key[1], reference=key[2])
            )
    return sorted(result, key=lambda v: v["t"]), len(data)


def build(measure):
    keck = groups(base / "legj.csv")
    apf = groups(base / "legapf.csv")
    assert (
        sha256((base / "legpred.csv").read_bytes()).hexdigest()
        == (base / "legsha.txt").read_text().strip()
    )
    summary, visits = [], []
    for v in read(base / "legstars.csv"):
        k = v["name"]
        skip = {int(x["day"]) + i for x in keck[k] + apf[k] for i in (-1, 0, 1)}
        rows, total = nights(k, skip, measure)
        days = set(x["day"] for x in rows)
        assert not days & skip
        blocks = len({int(x["t"] // 28) for x in rows})
        channels = len(set(x["channel"] for x in rows))
        dt = max(days) - min(days) if days else 0
        valid = len(days) >= 30 and blocks >= 10 and dt >= 365
        summary.append(
            dict(
                name=k,
                free=total,
                days=len(days),
                blocks=blocks,
                span=dt,
                channels=channels,
                eligible=int(valid),
                instruments="|".join(sorted(set(x["instrument"] for x in rows))),
            )
        )
        if valid:
            visits += rows
    print(
        len({x["name"] for x in visits}),
        len({(x["name"], x["day"]) for x in visits}),
        len(visits),
        sum(x["n"] for x in visits),
    )
    write("legcoverage.csv", summary)
    if measure:
        write("legvisit.csv", visits)


if __name__ == "__main__":
    build("--measure" in sys.argv)
