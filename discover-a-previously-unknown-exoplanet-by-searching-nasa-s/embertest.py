"""Score the independent older sector and test coincidence over the bounded period drift."""

import hashlib
import subprocess
import sys
import time

from emberbridge import (
    Path,
    base,
    bridge,
    checks,
    control,
    day,
    np,
    read,
    retrieve,
    write,
)
from emberrun import selected

limit = {"bright": 0.025, "medium": 0.015, "faint": 0.010}
draws = 131072


def randomize(t, z, r, b, draws):
    p, e, d = [float(r[k]) for k in ["period", "epoch", "duration"]]
    cycles = np.arange(
        int(np.floor((t[0] - e) / p)) - 2, int(np.ceil((t[-1] - e) / p)) + 3
    )
    half = b["half_sec"] / 86400.0
    ps = p + np.linspace(-half, half, b["trials"])
    w = round(d * day)
    loc = np.rint(
        ((e + cycles[:, None] * ps) - t[0]) * day + (0.5 if w % 2 == 0 else 0.0)
    ).astype("i4")
    seed = int(
        hashlib.sha256(f"{e:.7f}|{p:.7f}|{t[0]:.5f}".encode()).hexdigest()[:16], 16
    )
    rng = np.random.default_rng(seed)
    values = []
    for start in range(0, draws, 4096):
        size = min(draws - start, 4096)
        delta = np.rint((rng.random((size, len(cycles))) - 0.5) * p * day).astype("i4")
        if start == 0:
            delta = np.vstack([np.zeros(len(cycles), dtype="i4"), delta])
        blob = np.array(
            [len(z), len(ps), len(cycles), len(delta)], dtype="i4"
        ).tobytes()
        blob += (
            (z * int(r["sign"])).astype("f8").tobytes()
            + loc.tobytes()
            + delta.tobytes()
        )
        values.append(
            np.frombuffer(
                subprocess.check_output(["./embernull"], input=blob), dtype="f8"
            )
        )
    scores = np.concatenate(values)
    assert len(scores) == draws + 1 and np.isclose(scores[0], b["stat"], atol=1e-8)
    return int(sum(scores[1:] >= scores[0] - 1e-10)), np.quantile(scores[1:], 0.999)


def assess(t, y, r, baseline, bank, m, band):
    b, trace = bridge(r, t, y, baseline, bank)
    gate = (
        b["stat"] >= 6.4
        and b["drop"] >= 4.5
        and min(b["raw"], b["corr"]) >= 5.5
        and b["n"] >= 4
        and b["positive"] > 0.6 * b["n"]
    )
    ge, tail, upper = -1, 1.0, -1.0
    if gate:
        ge, upper = randomize(
            t, bank[round(float(r["duration"]) * day)][0], r, b, draws
        )
        tail = min(1.0, m * (ge + 1) / (draws + 1))
    return dict(
        **b,
        gate=int(gate),
        ge=ge,
        q999=upper,
        forecasts=m,
        tail=tail,
        repeat=int(gate and tail <= limit[band]),
    ), trace


def test():
    r = read(
        "embercontrol.csv"
        if Path("embercontrol.csv").exists()
        else base / "embercontrol.csv"
    )[0]
    t0, *_ = retrieve(control)
    out = []
    for f in checks:
        t, y, _, _ = retrieve(f)
        x, _ = assess(t, y, r, np.ptp(t0), {}, 1, "bright")
        print(f, x["stat"], x["ge"], x["tail"], flush=True)
        out.append(dict(file=f, **x))
    write("embernull.csv", out)


def run(band, extended=False):
    plan = {r["tic"]: r for r in read("emberplan.csv") if r["band"] == band}
    src = read(f"ember_{band}.csv")
    assert set(r["tic"] for r in src) == set(plan)
    pred = [x for x in src if selected(x)]
    suffix = band
    if extended and pred:
        extra = read(f"emberlocked_{band}.csv")
        assert all(q["file"] == plan[q["tic"]]["search"] for q in extra)
        assert [
            {k: q[k] for k in pred[0]} for q in extra if q["method"] == "original"
        ] == pred
        pred = extra
        suffix = "both_" + band
    print("locked forecasts", len(pred), flush=True)
    if not pred:
        return
    out = []
    trace = []
    failures = 0
    for k in sorted(set(x["tic"] for x in pred), key=int):
        f = plan[k]["hold"]
        try:
            t, y, meta, sha = retrieve(f, save="--stream" not in sys.argv)
            failures = 0
        except Exception as ex:
            print("retry", k, str(ex)[:135], flush=True)
            failures += 1
            if failures >= 3:
                raise
            time.sleep(20)
            continue
        bank = {}
        for r in [v for v in pred if v["tic"] == k]:
            baseline = float(r["hi"]) - float(r["lo"])
            q, a = assess(t, y, r, baseline, bank, len(pred), band)
            method = r.get("method", "original")
            out.append(dict(tic=k, file=f, sha=sha, method=method, **q))
            trace.extend(
                dict(tic=k, sign=r["sign"], rank=r["rank"], method=method, **b)
                for b in a
            )
            print(
                k,
                r["sign"],
                r["rank"],
                round(q["stat"], 3),
                q["ge"],
                q["repeat"],
                flush=True,
            )
        write("embertest_" + suffix + ".csv", out)
        if trace:
            write("embertrace_" + suffix + ".csv", trace)
    assert len(out) == len(pred)


if __name__ == "__main__":
    if sys.argv[1] == "control":
        test()
    else:
        run(sys.argv[1], "--both" in sys.argv)
