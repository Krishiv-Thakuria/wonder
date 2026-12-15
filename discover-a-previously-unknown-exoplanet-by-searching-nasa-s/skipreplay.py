"""Replay every published pair on training observations and verify native center rounding."""

from skiptest import read, base, defaultdict, unmask, evaluate, np, write
from identify109 import run


def check(control=False):
    f = "skipcontrols" if control else "skiptrain"
    a = read(f + ".csv")
    hours = defaultdict(list)
    for x in a:
        hours[x["tic"]].append(x)
    ev = []
    for v in read(base / "sample109.csv"):
        k = v["tic"]
        if k not in hours:
            continue
        out, e, _ = evaluate(unmask(v) if control else v, hours[k], "train")
        for x in out:
            assert int(x["n"]) == x["windows"] and int(x["both"]) == x["positive"], x
            assert np.allclose(
                [float(x[a]) for a in ["pdc", "sap", "omit"]],
                [x[a] for a in ["held_pdc", "held_sap", "leave"]],
                rtol=0,
                atol=2e-7,
            ), x
        ev.extend(e)
        print(k, len(e), flush=True)
    write(f + "_events.csv", ev)
    print("reproduced", len(a), "clocks from", len(ev), "windows")


if __name__ == "__main__":
    check(True)
    check()
    run([dict(v, score=v["omit"]) for v in read("skiptrain.csv")], "skip")
