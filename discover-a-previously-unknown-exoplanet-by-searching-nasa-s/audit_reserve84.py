"""Offline recount of the registered tests from predictions, archive ledger and shifted maxima."""

import csv, collections, statistics


def read(name):
    with open(name + "84.csv") as f:
        return list(csv.DictReader(f))


def audit():
    predictions = read("reserve")
    ledger = read("archive")
    tests = read("outcome")
    shifts = read("reference")
    assert len(shifts) == 4096 and len(predictions) == 480 and len(ledger) == 537
    assert {(v["tic"], v["sector"]) for v in ledger} == {
        (v["tic"], s) for v in predictions for s in v["extra"].split()
    }
    print("Archive", collections.Counter(r["result"] for r in ledger))
    print(
        "Untested", sorted({r["tic"] for r in predictions} - {r["tic"] for r in tests})
    )
    pairs = collections.Counter(r["tic"] for r in tests)
    assert all(count == 12 for count in pairs.values())
    print(
        "Used",
        len(pairs),
        sum(int(r["used"]) for r in tests if r["rank"] == "1" and r["sign"] == "1"),
    )
    null = [max(float(r["dip"]), float(r["rise"])) for r in shifts]
    print(
        "Shift maxima median and 95th percentile",
        statistics.median(null),
        sorted(null)[3891],
    )

    def key(r):
        return r["tic"], r["sign"], r["rank"]

    by_id = {key(r): r for r in predictions}
    assert len({key(r) for r in tests}) == len(tests)
    stats = {sign: collections.Counter() for sign in ("1", "-1")}
    for r in tests:
        assert all(r[k] == v for k, v in by_id[key(r)].items())
        score = min(float(r["corr"]), float(r["raw"]))
        assert score == float(r["weak"])
        n = sum(s >= score for s in null)
        assert n == int(r["joint"])
        ok = int(r["cycles"]) >= 6 and int(r["in_sectors"]) >= 3
        counts = stats[r["sign"]]
        counts["tested"] += 1
        for name, rule in [
            ("coverage", ok),
            ("score3", score >= 3),
            ("omit2", float(r["drop_sector"]) >= 2),
            ("shifts", (1 + n) / 4097 <= 0.05),
        ]:
            if not rule:
                ok = False
            if ok:
                counts[name] += 1
        assert int(ok) == int(r["passes"])
    for sign in stats:
        print(sign, stats[sign])
        for r in [x for x in tests if x["sign"] == sign][:4]:
            print(
                r["tic"],
                round(float(r["period"]), 6),
                r["cycles"],
                r["in_sectors"],
                *[round(float(r[k]), 3) for k in ["corr", "raw", "drop_sector"]],
                r["individual"],
                r["joint"],
                r["passes"],
            )
    print("Rechecked", len(tests), "rows")


if __name__ == "__main__":
    audit()
