"""Assess the dependence of target-vs-neighbor discrimination on injection strength.
Cache the count-matched per-sector normal equations to allow fast offline reruns.
"""

from pathlib import Path
import csv, sys
import numpy as np
from measure import write


def aggregate(tag):
    out = []
    for f in sorted(Path("inject" + tag).glob("*.csv")):
        records = list(csv.DictReader(f.open()))
        groups = {}
        for r in records:
            groups.setdefault((r["trial"], r["source"]), []).append(
                [float(r[k]) for k in ["num0", "num1", "den0", "den1"]]
            )
        actual = groups["signal", "actual"]
        trials = [
            t for (t, s), a in groups.items() if s == "empty" and len(a) == len(actual)
        ]
        if not trials:
            continue
        for name in ["actual", "empty", "target", "neighbor"]:
            for t in ["signal"] if name == "actual" else trials:
                a = groups[t, name]
                assert len(a) == len(actual)
                num0, num1, den0, den1 = np.sum(a, axis=0)
                out.append(
                    dict(
                        sector=records[0]["sector"],
                        kind=records[0]["kind"],
                        source=name,
                        trial=t,
                        n=len(a),
                        num0=num0,
                        num1=num1,
                        den0=den0,
                        den1=den1,
                    )
                )
    write("normal" + tag + ".csv", out)


def measure(tag):
    d = list(csv.DictReader(open("normal" + tag + ".csv")))
    depth = {"1438": 107, "6257": 210}[tag]
    rng = np.random.default_rng(625714)
    draws = np.zeros((3, 5000, 4))
    obs = np.zeros(4)
    keys = sorted(set(int(r["sector"]) for r in d))
    for j in keys:

        def matrix(name):
            return np.array(
                [
                    [float(r[k]) for k in ["num0", "num1", "den0", "den1"]]
                    for r in d
                    if r["source"] == name and int(r["sector"]) == j
                ]
            )

        obs += matrix("actual")[0]
        samples = np.stack([matrix(n) for n in ("empty", "target", "neighbor")])
        assert np.allclose(
            samples[:, :, 2:], samples[:1, :, 2:], rtol=1.0e-6, atol=1.0e-12
        )
        draws += samples[:, rng.integers(samples.shape[1], size=5000)]

    def score(a):
        return np.maximum(a[..., :2], 0) ** 2 / a[..., 2:]

    delta = score(obs)[0] - score(obs)[1]
    print(
        tag,
        len(keys),
        "observed margin",
        round(delta, 3),
        "inferred depth if on either source",
        (obs[:2] / obs[2:]).round(2),
    )
    out = []
    for source, index in [("target", 1), ("neighbor", 2)]:
        for scale in [0.5, 0.75, 1.0, 1.25]:
            sim = draws[0] + scale * (draws[index] - draws[0])
            q = score(sim)
            diff = q[:, 0] - q[:, 1]
            v = dict(
                source=source,
                depth_ppm=scale * depth,
                draws=len(diff),
                observed_gap=delta,
                median_gap=np.median(diff),
                target_wins=sum(diff > 0),
                neighbor_wins=sum(diff < 0),
                reach_observed_gap=sum(diff >= delta),
                reach_observed_peak=sum(np.max(q, axis=1) >= max(score(obs))),
            )
            print(
                source,
                scale,
                v["target_wins"],
                v["neighbor_wins"],
                v["reach_observed_gap"],
                v["reach_observed_peak"],
            )
            out.append(v)
    write("strength" + tag + ".csv", out)


if __name__ == "__main__":
    tag = sys.argv[1]
    if "--aggregate" in sys.argv:
        aggregate(tag)
    measure(tag)
