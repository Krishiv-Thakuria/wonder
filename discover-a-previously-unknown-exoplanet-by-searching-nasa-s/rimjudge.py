"""Two interleaved withheld samples. Include every prediction in the phase competition."""

from rimscan import group, targets, series, source, prefix, sys, write
from insidejudge import evaluate, B


def judge(k, a, b, forecast):
    initial, start = evaluate(k, a, [], forecast)
    before = {(r["kic"], r["sign"], r["rank"]): r for r in initial}
    results, detail = evaluate(k, a, b, forecast, before)
    for r in results:
        adjusted = min(1.0, 128 * (r["ge"] + 1) / (B + 1))
        passed = bool(
            r["eligible"]
            and r["combined"] >= 4.4
            and r["clean"] >= 3.5
            and r["quarters"] >= 4
            and r["signs"] >= 0.65 * r["quarters"]
            and adjusted <= 0.05
        )
        r.update(adjusted=adjusted, passed=int(passed))
    for r in detail:
        r["sample"] = "confirm"
    for r in start:
        r["sample"] = "check"
    return results, start + detail


def run(batch):
    stem = prefix(batch)
    plan = group(batch, "index")
    train = group(batch, "train")
    held = group(batch, "test")
    fcast = group(batch, "pred")
    assert set(train) == set(held) and set(fcast) <= set(held)
    rows = []
    parts = []
    hashes = set()
    for r in targets(batch):
        k = r["kic"]
        if k not in train:
            assert len(plan[k]) < 13
            continue
        files = train[k] + held[k]
        expect = {(v["name"], v["sample"]) for v in plan[k]}
        assert len(files) == len(expect)
        assert {(v["name"], v["sample"]) for v in files} == expect
        assert all(x["sample"] == "train" for x in train[k])
        assert all(x["sample"] in ["check", "confirm"] for x in held[k])
        for v in files:
            assert v["sha"] not in hashes
            hashes.add(v["sha"])
        if k not in fcast:
            continue
        assert len(fcast[k]) == 8
        a, b = [
            series([v for v in held[k] if v["sample"] == tag], r)
            for tag in ["check", "confirm"]
        ]
        v, x = judge(k, a, b, fcast[k])
        rows += v
        parts += x
        print(
            k,
            len(a),
            len(b),
            sum(z["eligible"] for z in v),
            sum(z["passed"] for z in v),
            flush=True,
        )
    assert len(rows) == sum(map(len, fcast.values()))
    write(stem + "score.csv", rows)
    write(stem + "parts.csv", parts)
    print("total", len(rows), sum(v["passed"] for v in rows), flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]))
