"""Independent-era test with a single bounded drift and family-wise phase shifts."""

from latealias import read, write, makebank, resolve, Path, np
from lateverify import phases, draws
from compact109 import cache
import time, sys


def score(v, forecasts, number):
    bank = makebank(v, forecasts)
    u = phases(len(bank[1]), v["tic"])
    maximum = np.full(draws, -1e6)
    scores = []
    events = []
    for clock in forecasts:
        result, hist, null = resolve(clock, bank, u)
        result["individual"] = int((null >= result["stat"]).sum())
        scores.append(result)
        events.extend(hist)
        maximum = np.maximum(maximum, null)
    for result in scores:
        ge = int((maximum >= result["stat"]).sum())
        adj = min(1.0, number * (ge + 1) / (draws + 1))
        keep = (
            result["trainweak"] >= 5
            and result["traindrop"] >= 2
            and result["stat"] >= 4
            and min(result["pdc"], result["sap"]) >= 3.5
            and min(result["pdc_line"], result["sap_line"]) >= 2.0
            and result["positive_sectors"] >= 2
            and result["positive"] >= 4
            and adj <= 0.05
        )
        result.update(ge=ge, adjusted=adj, passed=int(keep))
    return scores, events


def run(watch):
    dest = Path("backwork")
    dest.mkdir(exist_ok=True)
    sample = read("latestars.csv")
    forecasts = read("latechosen.csv")
    assert {r["tic"] for r in forecasts} == {r["tic"] for r in sample}
    while True:
        missing = 0
        for i, v in enumerate(sample):
            label = v["tic"]
            out = dest / (label + ".csv")
            if out.exists():
                continue
            if not all((cache / (f + ".npz")).exists() for f in v["hold"].split()):
                missing += 1
                continue
            start = time.monotonic()
            scores, events = score(
                v, [r for r in forecasts if r["tic"] == label], len(sample)
            )
            if events:
                write(dest / (label + ".events"), events)
            write(out, scores)
            print(
                i,
                label,
                len(events),
                round(max(r["stat"] for r in scores), 3),
                sum(r["passed"] for r in scores),
                round(time.monotonic() - start, 3),
                flush=True,
            )
        if not missing:
            break
        if not watch or (
            Path("latefiles_hold.csv").exists()
            and len(read("latefiles_hold.csv"))
            == sum(len(r["hold"].split()) for r in sample)
        ):
            print("Outstanding", missing)
            return
        time.sleep(40)
    scores = []
    events = []
    for v in sample:
        path = dest / (v["tic"] + ".csv")
        scores += read(path)
        if path.with_suffix(".events").exists():
            events += read(path.with_suffix(".events"))
    write("latehistory.csv", scores)
    write("latehistoryevents.csv", events)
    print(len(scores), len(events), sum(int(r["passed"]) for r in scores))


if __name__ == "__main__":
    run("--watch" in sys.argv)
