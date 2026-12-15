"""Check reverse-search trials from published windows, forecasts and shifted maxima."""

from bisect import bisect_left
from collections import defaultdict
from itertools import product, islice
from pathlib import Path
import csv, sys, gzip, hashlib, math
from beatlist import read, write


def pack():
    # Compressed blocks keep large result tables easy to retrieve individually.
    manifest = []
    for tag, size in [("backtest", 8000), ("backevents", 45000)]:
        with open(tag + ".csv", "rb") as f:
            header = f.readline()
            for i in range(1, 500):
                rows = list(islice(f, size))
                if not rows:
                    break
                data = header + b"".join(rows)
                assert len(rows) == data.count(b"\n") - 1
                z = gzip.compress(data, compresslevel=6, mtime=0)
                assert len(z) < 2_500_000
                filename = f"{tag}_{i:02}.csv.gz"
                Path(filename).write_bytes(z)
                manifest.append(
                    dict(
                        tag=tag,
                        file=filename,
                        n=len(rows),
                        sha=hashlib.sha256(data).hexdigest(),
                    )
                )
    write("backarchive.csv", manifest)


def stream(tag):
    for b in read("backarchive.csv"):
        if b["tag"] != tag:
            continue
        data = gzip.decompress(Path(b["file"]).read_bytes())
        assert hashlib.sha256(data).hexdigest() == b["sha"]
        assert int(b["n"]) == data.count(b"\n") - 1
        yield from csv.DictReader(data.decode().splitlines())


def source(r):
    return (r["epic"], r["tic"], r["sign"], r["rank"])


def name(r):
    return source(r) + (r["version"], r["flags"])


def near(a, b):
    assert math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-9), (a, b)


def basic(r):
    return (
        int(r["n"]) >= 4
        and int(r["positive"]) >= 3
        and int(r["quarters"]) >= 3
        and float(r["lower"]) >= 3
        and float(r["drop"]) >= 2
    )


def verify():
    hosts = {r["epic"]: r for r in read("backhosts.csv")}
    pred = read("backpred.csv")
    files = read("backk2files.csv")
    available = {r["epic"] for r in files}
    assert len(available) == len(files) == len({r["sha256"] for r in files})
    missing = sorted({v["epic"] for v in pred} - available)
    print("missing host products", missing)
    for r in files:
        k = r["epic"]
        assert r["campaign"] == hosts[k]["campaigns"] and k in r["url"]
        assert len(r["sha256"]) == 64 and int(r["bytes"]) % 2880 == 0
    forecasts = {source(v): v for v in pred if v["epic"] in available}
    expected = {
        k + u for k in forecasts for u in product(("initial", "fit"), ("clean", "plus"))
    }
    tests = list(stream("backtest"))
    assert {name(r) for r in tests} == expected and len(tests) == len(expected)
    maxima = read("backmax.csv")
    assert list(map(lambda r: int(r["id"]), maxima)) == list(range(1, 8193))
    for r in maxima:
        for tag in ("_dip", "_rise"):
            assert float(r["top" + tag]) <= float(r["all" + tag])
    cuts = {
        f: sorted(max(float(r[f + "_dip"]), float(r[f + "_rise"])) for r in maxima)
        for f in ("top", "all")
    }
    ev = defaultdict(list)
    for r in stream("backevents"):
        k = name(r)
        assert k in expected
        ev[k].append(
            (float(r["btjd"]), int(r["quarter"]), float(r["cor"]), float(r["pld"]))
        )
    for r in tests:
        clock = forecasts[source(r)]
        pre = "" if r["version"] == "initial" else "fit_"
        for f in ("epoch", "period"):
            near(clock[pre + f], r[f])
        near(clock["width"], r["width"])
        p, e = float(r["period"]), float(r["epoch"])
        rows = ev[name(r)]
        n = len(rows)
        assert int(r["n"]) == n and int(r["quarters"]) == len({u[1] for u in rows})
        assert int(r["positive"]) == sum(min(u[2:]) > 0 for u in rows)
        last = -math.inf
        previous = 1
        for t, q, c, d in rows:
            assert (
                t - last > p - 0.007 and previous <= q <= 4 and max(abs(c), abs(d)) <= 5
            )
            assert abs(t - e - p * round((t - e) / p)) <= 1 / 288 + 1e-8
            assert abs(t * 144 - round(t * 144)) < 1e-7
            last, previous = t, q
        weak = math.inf
        drop = math.inf
        for j, f in enumerate(["cor", "pld"], 2):
            z = [u[j] for u in rows]
            value = sum(z) / math.sqrt(max(1, n))
            near(r[f], value)
            weak = min(weak, value)
            omit = (sum(z) - max(z)) / math.sqrt(n - 1) if n >= 2 else 0
            drop = min(drop, omit)
        near(r["lower"], weak)
        near(r["drop"], drop)
        # The stored statistic is used for ties in the resampling distribution.
        weak = float(r["lower"])
        a = 8192 - bisect_left(cuts["top"], weak)
        b = 8192 - bisect_left(cuts["all"], weak)
        first = r["rank"] == "1"
        assert r["first_exceed"] == (str(a) if first else "")
        assert int(r["all_exceed"]) == b >= int(r["own"]) >= 0
        assert not first or a >= int(r["own"])
        assert int(r["primary_pass"]) == (first and a <= 408 and basic(r))
        assert int(r["wide_pass"]) == (b <= 408 and basic(r))
    print(
        "products",
        len(available),
        "tests",
        len(tests),
        "events",
        sum(map(len, ev.values())),
    )
    print("95% cutoffs", cuts["top"][-409], cuts["all"][-409])
    for s in ["1", "-1"]:
        for group in ("first", "all"):
            rows = [
                v
                for v in tests
                if v["sign"] == s and (group == "all" or v["rank"] == "1")
            ]
            print(
                s,
                group,
                len(rows),
                "basic",
                sum(map(basic, rows)),
                "passes",
                sum(
                    int(v["primary_pass" if group == "first" else "wide_pass"])
                    for v in rows
                ),
            )
            print(
                "leaders",
                [
                    (
                        v["epic"],
                        v["rank"],
                        v["version"],
                        v["flags"],
                        round(float(v["lower"]), 2),
                        v["all_exceed"],
                    )
                    for v in sorted(rows, key=lambda v: -float(v["lower"]))[:3]
                ],
            )


if __name__ == "__main__":
    if "--pack" in sys.argv:
        pack()
    verify()
