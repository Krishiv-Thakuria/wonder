"""Apply the fixed independent-quarter test to the longer periods, accounting for two searches."""

from dawnhold import score, source, series, write, sys
from raysearch import controls


def check(k, rows, pred, mask):
    vals, contrib = score(k, pred, series(rows, mask))
    for r in vals:
        r["coarse"] = r.pop("fourier")
        r["across_both"] = min(1.0, 2 * r["adjusted"])
        r["both_pass"] = int(r["passed"] and r["across_both"] <= 0.05)
    return vals, contrib


def calibration():
    out = []
    forecasts = source("raycontrols.csv")
    for k, c, files, m in controls():
        pred = [r for r in forecasts if r["kic"] == k]
        vals, _ = check(k, files[1::3], pred, m)
        for a, b in zip(vals, pred):
            a.update(name=c["name"], hit=b["hit"], known=c["p"])
        print(
            k,
            c["name"],
            round(vals[0]["stat"], 2),
            sum(int(r["hit"]) * r["both_pass"] for r in vals),
            sum(r["both_pass"] for r in vals),
            flush=True,
        )
        out.extend(vals)
    write("rayheldctrl.csv", out)


def follow(group):
    stem = f"dawn{group:02}_"
    data = source(stem + "check.csv")
    mask = source("dawnmasks.csv")
    pred = source(f"ray{group:02}_pred.csv")
    fields = source(stem + "fields.csv")
    train = source(stem + "train.csv")
    assert all(r["sample"] == "train" for r in train) and all(
        r["sample"] == "check" for r in data
    )
    assert not {r["sha"] for r in train} & {r["sha"] for r in data}
    assert (
        {r["kic"] for r in fields}
        == {r["kic"] for r in pred}
        == {r["kic"] for r in data}
    )
    results = []
    details = []
    for field in fields:
        k = field["kic"]
        obs = [r for r in data if r["kic"] == k]
        assert len(obs) == int(field["check"])
        vals, contrib = check(
            k,
            obs,
            [r for r in pred if r["kic"] == k],
            [r for r in mask if r["kic"] == k],
        )
        results.extend(vals)
        details.extend(contrib)
        print(
            k,
            max(round(r["stat"], 2) for r in vals),
            sum(r["both_pass"] for r in vals),
            flush=True,
        )
    write(f"ray{group:02}_out.csv", results)
    write(f"ray{group:02}_quarter.csv", details)


if __name__ == "__main__":
    if sys.argv[1] == "control":
        calibration()
    else:
        follow(int(sys.argv[1]))
