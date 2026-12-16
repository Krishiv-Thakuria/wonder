"""The third Kepler comparison. Reuse DAWN's quarter rotations and apply all three penalties."""

from dawnhold import score, source, sys, write
from raycurve import curves, controls


def groups(group):
    if group == "control":
        pred = source("curvecontrols.csv")
        for k, c, files, m in controls():
            yield k, [r for r in pred if r["kic"] == k], files[1::3], m
        return
    tag = f"{int(group):02}_"
    data = source("dawn" + tag + "check.csv")
    mask = source("dawnmasks.csv")
    pred = source("curve" + tag + "pred.csv")
    fields = source("dawn" + tag + "fields.csv")
    train = source("dawn" + tag + "train.csv")
    assert all(r["sample"] == "train" for r in train) and all(
        r["sample"] == "check" for r in data
    )
    assert not {r["sha"] for r in train} & {r["sha"] for r in data}
    assert (
        {r["kic"] for r in fields}
        == {r["kic"] for r in pred}
        == {r["kic"] for r in data}
    )
    for field in fields:
        k = field["kic"]
        obs = [r for r in data if r["kic"] == k]
        assert len(obs) == int(field["check"])
        yield (
            k,
            [r for r in pred if r["kic"] == k],
            obs,
            [r for r in mask if r["kic"] == k],
        )


def run(group):
    out = []
    detail = []
    for k, pred, files, m in groups(group):
        vals, contrib = score(k, pred, curves(files, m))
        for r, v in zip(vals, pred):
            r["local"] = r.pop("fourier")
            r["across_three"] = min(1.0, r["adjusted"] * 3.0)
            r["all_pass"] = int(r["passed"] and r["across_three"] <= 0.05)
            if group == "control":
                r.update(name=v["name"], hit=v["hit"], known=v["truth"])
        out += vals
        detail += contrib
        print(
            k,
            max(round(v["stat"], 2) for v in vals),
            sum(v["all_pass"] for v in vals),
            flush=True,
        )
    if group == "control":
        write("curveheldctrl.csv", out)
    else:
        write(f"curve{int(group):02}_out.csv", out)
        write(f"curve{int(group):02}_quarter.csv", detail)


if __name__ == "__main__":
    run(sys.argv[1])
