"""Recompute the repeat survey's bookkeeping and event statistics offline."""

import csv
import gzip
import math
import sys
from collections import defaultdict
from pathlib import Path
from statistics import median


def load(name):
    where = Path(__file__).resolve().parent
    if name.endswith(".csv.gz"):
        stem = name[:-7]
        for folder in [Path("."), where]:
            plain = folder / (stem + ".csv")
            if plain.exists():
                with plain.open() as h:
                    yield from csv.DictReader(h)
                return
            parts = sorted(folder.glob(stem + ".*.csv.gz"))
            if parts:
                for path in parts:
                    with gzip.open(path, "rt") as h:
                        yield from csv.DictReader(h)
                return
    path = Path(name)
    if not path.exists():
        path = where / name
    with gzip.open(path, "rt") if path.suffix == ".gz" else path.open() as h:
        yield from csv.DictReader(h)


def package(stem, rows):
    # Split at complete rows. The header is present in every part.
    from itertools import islice

    files = []
    with open(stem + ".csv", "rb") as source:
        header = source.readline()
        while True:
            chunk = b"".join(islice(source, rows))
            if not chunk:
                break
            path = Path(f"{stem}.{len(files) + 1:02d}.csv.gz")
            path.write_bytes(gzip.compress(header + chunk, mtime=0))
            files.append(path)
            print(path, path.stat().st_size)
    assert sorted(Path(".").glob(stem + ".*.csv.gz")) == files


def key(r):
    return (r["tic"], int(r["sign"]), int(r["rank"]))


def near(x, y):
    assert math.isclose(float(x), float(y), rel_tol=3.0e-6, abs_tol=3.0e-5), (x, y)


def merit(r):
    return min(float(r["weak"]), float(r["drop"]) + 1.6, float(r["linear"]) + 1.0)


def group(path):
    out = defaultdict(list)
    for r in load(path):
        out[key(r)].append(r)
    return out


def verify_files(stars, mode):
    seen = {}
    for f in load(f"latefiles_{mode}.csv"):
        assert f["file"] not in seen
        assert len(f["sha256"]) == 64 and int(f["sha256"], 16) > 0 and int(f["n"]) > 0
        seen[f["file"]] = f["tic"]
    assert seen == {f: r["tic"] for r in stars for f in r[mode].split()}
    return len(seen)


def training(stars):
    candidates = group("latepred.csv")
    events = group("lateevents.csv.gz")
    assert len(candidates) == 20 * len(stars) and set(candidates) == set(events)
    chosen = []
    summary = []
    for s in stars:
        name = s["tic"]
        files = s["search"].split()
        good = {int(f.split("-")[1][1:]) for f in files}
        assert min(good) >= 98 and max(good) <= 109
        assert max(int(f.split("-")[1][1:]) for f in s["hold"].split()) < 98
        for sign in [1, -1]:
            rows = []
            for rank in range(1, 11):
                k = name, sign, rank
                assert len(candidates[k]) == 1
                r = candidates[k][0]
                a = events[k]
                n = len(a)
                assert (
                    n == int(r["windows"])
                    and len({(v["sector"], v["cycle"]) for v in a}) == n
                )
                assert set(int(v["sector"]) for v in a) <= good
                assert sum(min(float(v["z"]), float(v["zraw"])) > 0 for v in a) == int(
                    r["positive"]
                )
                totals = []
                leave = []
                for field in ("z", "zraw"):
                    q = [float(v[field]) for v in a]
                    totals.append(sum(q) / math.sqrt(n))
                    for sector in good:
                        y = [z for z, v in zip(q, a) if int(v["sector"]) != sector]
                        leave.append(sum(y) / math.sqrt(max(1, len(y))))
                near(r["weak"], min(totals))
                near(r["drop"], min(leave))
                for v in a:
                    dt = (
                        float(v["time"])
                        - float(r["new_e"])
                        - int(v["cycle"]) * float(r["new_p"])
                    )
                    assert abs(dt) * 1440 <= 1.0001
                rows.append(r)
            used = []
            for r in sorted(rows, key=merit, reverse=True):
                p = float(r["new_p"])
                if any(
                    min(abs(p / q - round(p / q)), abs(q / p - round(q / p))) < 0.0015
                    for q in used
                ):
                    continue
                used.append(p)
                chosen.append(key(r))
                a = events[key(r)]
                summary.append(
                    dict(
                        tic=name,
                        sample=s["sample"],
                        sign=sign,
                        rank=r["rank"],
                        priority=len(used),
                        days=p,
                        minutes=1440 * float(r["d"]),
                        merit=merit(r),
                        weak=r["weak"],
                        drop=r["drop"],
                        windows=len(a),
                        positive=r["positive"],
                        median_ppm=median(float(x["depth"]) for x in a),
                        median_raw=median(float(x["sap"]) for x in a),
                    )
                )
                if len(used) == 4:
                    break
    forecast = list(load("latechosen.csv"))
    assert chosen == list(map(key, forecast))
    for r in forecast:
        assert all(r[k] == v for k, v in candidates[key(r)][0].items())
        near(r["merit"], merit(r))
    assert [x["tic"] for x in load("latecontrol.csv")] == [
        r["tic"] for r in stars[1::4]
    ]
    print(
        "verified",
        len(stars),
        "stars",
        len(candidates),
        "peaks",
        sum(map(len, events.values())),
        "windows",
        len(chosen),
        "forecasts",
    )
    for sign in [1, -1]:
        rows = [r for r in summary if r["sign"] == sign]
        print(
            "sign",
            sign,
            len(rows),
            "training eligible",
            sum(float(r["weak"]) >= 5 and float(r["drop"]) >= 2 for r in rows),
            "merit >= 7",
            sum(r["merit"] >= 7 for r in rows),
        )
    if "--write" in sys.argv:
        with open("lateaudit.csv", "w") as h:
            writer = csv.DictWriter(
                h, fieldnames=summary[0].keys(), lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(summary)
    return forecast


def earlier(stars, forecast, stem="latehistory", suffix="events", methods=1):
    events = group(stem + suffix + ".csv.gz")
    rows = list(load(stem + ".csv"))
    assert list(map(key, rows)) == list(map(key, forecast))
    assert set(events) <= set(map(key, rows))
    allowed = {
        s["tic"]: {int(f.split("-")[1][1:]) for f in s["hold"].split()} for s in stars
    }
    for r, u in zip(rows, forecast):
        for x, y in [
            ("training", "value"),
            ("period", "new_p"),
            ("width", "d"),
            ("epoch", "new_e"),
            ("trainweak", "weak"),
            ("traindrop", "drop"),
        ]:
            near(r[x], u[y])
        a = events[key(r)]
        n = len(a)
        assert n == int(r["windows"])
        assert {int(v["sector"]) for v in a} <= allowed[r["tic"]]
        pos = [v for v in a if min(float(v["pdc"]), float(v["sap"])) > 0]
        assert len(pos) == int(r["positive"]) and len(
            {v["sector"] for v in pos}
        ) == int(r["positive_sectors"])
        for col in ["pdc", "sap", "pdc_line", "sap_line"]:
            near(r[col], sum(float(v[col]) for v in a) / math.sqrt(max(n, 1)))
        z = [
            0.375 * (float(v["pdc"]) + float(v["sap"]))
            + 0.125 * (float(v["pdc_line"]) + float(v["sap_line"]))
            for v in a
        ]
        if n:
            assert n >= 6 and len({v["sector"] for v in a}) >= 2
            stats = [sum(z) / math.sqrt(n)]
            for sec in allowed[r["tic"]]:
                w = [h for v, h in zip(a, z) if int(v["sector"]) != sec]
                stats.append(sum(w) / math.sqrt(max(len(w), 1)) + 1.6)
            near(r["stat"], min(stats))
        else:
            near(r["stat"], -1.0e6)
        assert 0 <= int(r["individual"]) <= int(r["ge"]) <= 32768
        adj = min(1, (int(r["ge"]) + 1) * len(stars) * methods / 32769)
        near(adj, r["adjusted"])
        ok = (
            adj <= 0.05
            and float(u["weak"]) >= 5
            and float(u["drop"]) >= 2
            and float(r["stat"]) >= 4
            and min(float(r["pdc"]), float(r["sap"])) >= 3.5
            and min(float(r["pdc_line"]), float(r["sap_line"])) >= 2
            and len(pos) >= 4
            and int(r["positive_sectors"]) >= 2
        )
        assert ok == bool(int(r["passed"]))
    print(
        "checked",
        len(rows),
        "earlier tests,",
        sum(int(r["passed"]) for r in rows),
        "passes",
    )


if __name__ == "__main__":
    if "--package" in sys.argv:
        if "--earlier" in sys.argv:
            package("latehistoryevents", 24000)
        else:
            package("lateevents", 48000)
    stars = list(load("latestars.csv"))
    assert len(stars) == len({r["tic"] for r in stars}) == 193
    assert verify_files(stars, "search") == 668
    forecast = training(stars)
    if "--earlier" in sys.argv:
        assert verify_files(stars, "hold") == 715
        earlier(stars, forecast)
