"""Check the second small-star pass from its archived windows without FITS or executables."""

from lateaudit import (
    earlier,
    group,
    key,
    load,
    math,
    merit,
    near,
    package,
    sys,
    verify_files,
)


def main(test):
    stars = list(load("latestars.csv"))
    assert len(stars) == 193 and verify_files(stars, "search") == 668
    refs = {
        s["tic"]: {int(f.split("-")[1][1:]) for f in s["search"].split()} for s in stars
    }
    logs = list(load("again_train_log.csv"))
    assert {(r["tic"], int(r["sector"])) for r in logs} == {
        (k, v) for k in refs for v in refs[k]
    }
    assert len(logs) == 668
    print(
        "sectors with fitted modes",
        sum(int(r["modes"]) > 0 for r in logs),
        "samples masked",
        sum(int(r["masked"]) for r in logs),
    )
    trials = list(load("again_control.csv"))
    old = list(load("latecontrol.csv"))
    assert len(trials) == 3 * len(old) == 144
    for j in range(3):
        a = trials[j::3]
        for v, r in zip(a, old):
            assert v["tic"] == r["tic"] and int(v["waves"]) == int(v["flares"]) == int(
                j != 1
            )
            for k in ("width", "p"):
                near(v[k], r[k])
            near(v["ppm"], float(r["ppm"]) * (1 if j == 0 else 0.5))
        print(
            j,
            "top",
            sum(v["rank"] == "1" for v in a),
            "recovered",
            sum(int(v["rank"]) > 0 for v in a),
        )
    source = list(load("again_train.csv"))
    events = group("again_train_events.csv.gz")
    assert len(source) == len(events) == 1544 and {key(r) for r in source} == set(
        events
    )
    by_star = {(r["tic"], int(r["sign"]), int(r["priority_rank"])) for r in source}
    assert by_star == {
        (tic, s, i) for tic in refs for s in [1, -1] for i in range(1, 5)
    }
    for r in source:
        good = refs[r["tic"]]
        a = events[key(r)]
        n = len(a)
        assert n == int(r["windows"]) == len({(v["sector"], v["cycle"]) for v in a})
        assert {int(v["sector"]) for v in a} <= good
        assert int(r["positive"]) == sum(
            min(float(v["z"]), float(v["zraw"])) > 0 for v in a
        )
        for v in a:
            assert (
                abs(
                    float(v["time"])
                    - float(r["new_e"])
                    - int(v["cycle"]) * float(r["new_p"])
                )
                * 1440
                <= 1.0001
            )
        totals = []
        leave = []
        for field in ["z", "zraw"]:
            q = [float(v[field]) for v in a]
            totals.append(sum(q) / math.sqrt(n))
            for s in good:
                kept = [z for z, v in zip(q, a) if int(v["sector"]) != s]
                leave.append(sum(kept) / math.sqrt(max(1, len(kept))))
        near(r["drop"], min(leave))
        near(r["weak"], min(totals))
        near(r["merit"], merit(r))
    print(len(events), "selected forecasts", sum(map(len, events.values())), "windows")
    for s in [1, -1]:
        a = [r for r in source if int(r["sign"]) == s]
        print(
            s,
            "eligible",
            sum(float(r["weak"]) >= 5 and float(r["drop"]) >= 2 for r in a),
            "above seven",
            sum(merit(r) >= 7 for r in a),
        )
    if test:
        assert verify_files(stars, "hold") == 715
        earlier(stars, source, "again_test", "_events", 2)


if __name__ == "__main__":
    test = "--earlier" in sys.argv
    if "--package" in sys.argv:
        package(
            "again_test_events" if test else "again_train_events",
            24000 if test else 48000,
        )
    main(test)
