"""Compare two forecasts in observed time and pool the two predeclared shift tests."""

import sys

from cbscan import np, read, write


def intervals(r, field):
    p, a, d, h, speed = [
        float(r[c]) for c in ("period", "epoch", "width", "shift", "speed")
    ]
    b, e = float(field["p"]), float(field["t0"])
    assert abs(h * 2 * np.pi / b - speed) < 1e-9 and 0 <= speed < 1
    # Projected coordinate is monotone. Solve each contact with a common bracket.
    mid = a + np.arange(-2, int(1550 / p) + 3) * p
    x = mid[:, None] + np.array([-0.5, 0.5]) * d
    lo, hi = x - h, x + h

    def project(t):
        return t + h * np.sin(2 * np.pi * (t - e) / b)

    for _ in range(42):
        t = (lo + hi) / 2
        right = project(t) > x
        lo, hi = np.where(right, lo, t), np.where(right, t, hi)
    t = (lo + hi) / 2
    assert np.max(abs(project(t) - x)) < 1e-9
    t = t.clip(131.0, 1591.0)
    return t[t[:, 1] > t[:, 0]]


def overlap(a, b):
    common = np.maximum(
        0, np.minimum(a[:, None, 1], b[:, 1]) - np.maximum(a[:, None, 0], b[:, 0])
    ).sum()
    total = np.diff(a).sum() + np.diff(b).sum()
    return 2 * common / total


def components(control):
    suffix = "control" if control else ""
    return ["cb" + suffix, "phase" + suffix]


def forecasts(control=False):
    fields = {v["kic"]: v for v in read("cbcontrols.csv" if control else "cbstars.csv")}
    tags = components(control)
    rows = []
    for tag in tags:
        for r in read(tag + "pred.csv"):
            k = r["kic"]
            rows.append((tag, r, intervals(r, fields[k])))
    summary = []
    for tag, r, a in rows:
        rivals = [
            (overlap(a, b), int(s["rank"]), float(s["period"]))
            for other, s, b in rows
            if tag != other and r["kic"] == s["kic"] and r["sign"] == s["sign"]
        ]
        best = max(rivals, default=(0, -1, 0))
        ratio = float(r["period"]) / float(r["binary"])
        phases = np.mean(a, axis=1)
        orbit = np.exp(2j * np.pi * phases / float(r["binary"]))
        summary.append(
            dict(
                method=tag,
                kic=r["kic"],
                sign=r["sign"],
                rank=r["rank"],
                period=r["period"],
                ratio=ratio,
                cycles=len(a),
                hours=np.diff(a).sum() * 24,
                concentration=abs(orbit.mean()),
                twofold=abs((orbit**2).mean()),
                other_rank=best[1],
                other_period=best[2],
                overlap=best[0],
            )
        )
    write(("control" if control else "cb") + "agreement.csv", summary)
    for tag in tags:
        for sign in ("1", "-1"):
            a = [
                r
                for r in summary
                if r["method"] == tag and r["rank"] == "1" and r["sign"] == sign
            ]
            print(
                tag,
                sign,
                len(a),
                "overlap >=.3",
                sum(r["overlap"] >= 0.3 for r in a),
                "aligned >.95",
                sum(r["concentration"] > 0.95 for r in a),
            )
    return summary


def joint(control=False):
    tags = components(control)
    values = {}
    output = []
    for cat in ("first", "all"):
        stack = []
        for name in tags:
            ref = read(name + "max.csv")
            assert [int(r["id"]) for r in ref] == list(range(1, 8193))
            for sign in ("dip", "rise"):
                stack.append([float(r[cat + "_" + sign]) for r in ref])
        values[cat] = np.max(stack, axis=0)
    assert np.all(values["first"] <= values["all"])
    for name in tags:
        for r in read(name + "test.csv"):
            row = dict(method=name, **r)
            for cat, z in values.items():
                applies = cat == "all" or r["rank"] == "1"
                ge = int(sum(z >= float(r["held_score"])))
                passed = int(applies and ge <= 408 and int(r["basic"]))
                if applies:
                    assert ge >= int(r[cat + "_ge"]) and passed <= int(r[cat + "_pass"])
                row["joint_" + cat + "_ge"] = ge if applies else ""
                row["joint_" + cat + "_pass"] = passed
            output.append(row)
        for sign in ["1", "-1"]:
            pool = [r for r in output if r["method"] == name and r["sign"] == sign]
            winners = [r for r in pool if r["joint_first_pass"] or r["joint_all_pass"]]
            print(
                name,
                sign,
                "basic",
                sum(int(v["basic"]) for v in pool),
                "passed",
                len(winners),
                [(r["kic"], r["period"], r["held_score"]) for r in winners],
            )
    write(("control" if control else "cb") + "joint.csv", output)


if __name__ == "__main__":
    controls = "--controls" in sys.argv
    forecasts(controls)
    if "--train" not in sys.argv:
        joint(controls)
