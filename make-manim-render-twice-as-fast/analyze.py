"""Recalculate paired times, influence and cross-machine agreement from raw run files."""

import argparse
import hashlib
import json
import math
import statistics as stats
from collections import Counter
from fractions import Fraction
from pathlib import Path


def require(truth, reason):
    if not truth:
        raise ValueError(reason)


def digest(rows):
    return hashlib.sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()


def analyze(directory, pairs, published):
    def read(label, index):
        return json.loads((directory / f"{label}-{index}.json").read_text())

    ref = read("base", "verify")
    other = read("candidate", "verify")
    require(ref == other, "Frame, timing, stream or environment discrepancy")
    width, height, fps = ref["size"]
    require((width, height, fps) == tuple(published["size"]), "Wrong resolution or fps")
    names = list(ref["scenes"])
    require(names == list(published["scenes"]), "Wrong scenes or order")
    matches = {}
    cadence = {}
    for name, scene in ref["scenes"].items():
        raw, decoded = scene["raw"], scene["decoded"]
        prev = published["scenes"][name]
        require(len(raw) == len(decoded) == prev["frames"] > 0, name)
        times = [Fraction(pts) for pts, _ in decoded]
        require(times[0] == 0 and all(x < y for x, y in zip(times, times[1:])), name)
        cadence[name] = {
            "pts_minus_nominal_seconds": dict(Counter(
                str(t - Fraction(i, fps)) for i, t in enumerate(times)
            )),
            "duration_minus_nominal_seconds": str(
                Fraction(scene["timing"][1]) - Fraction(len(raw), fps)
            ),
        }
        for i, (pts, rgb) in enumerate(decoded):
            require(len(bytes.fromhex(raw[i])) == len(bytes.fromhex(rgb)) == 32, name)
        matches[name] = {
            "timing": scene["timing"] == prev["timing"],
            "raw": digest(raw) == prev["raw_digest"],
            "decoded": digest(decoded) == prev["decoded_digest"],
            "packets": ref["packets"][name] == prev["packet_digest"],
        }

    trials = []
    for label in ["base", "candidate"]:
        records = []
        for i in range(1, pairs + 1):
            timed = read(label, i)
            for field in ("versions", "size", "packets"):
                require(timed[field] == ref[field], f"{label} {i} {field}")
            seconds = timed["scenes"]
            require(list(seconds) == names, "Scene order")
            require(all(math.isfinite(t) and t > 0 for t in seconds.values()), "Invalid wall time")
            require(sum(seconds.values()) == timed["total"], "Wrong total")
            records.append(seconds)
        trials.append(records)

    def summarize(subset):
        a, b = [[sum(t[n] for n in subset) for t in runs] for runs in trials]
        ratios = [x / y for x, y in zip(a, b, strict=True)]
        return dict(release_s=stats.median(a), fork_s=stats.median(b),
                    speedup=stats.median(a) / stats.median(b), pair_ratios=ratios)

    all_times = summarize(names)
    slow = max(names, key=lambda n: summarize([n])["release_s"])
    return dict(
        pairs=pairs,
        frames=sum(len(s["raw"]) for s in ref["scenes"].values()),
        reference_versions=published["versions"], local_versions=ref["versions"],
        matches_previous_machine=matches,
        cadence=cadence,
        total=all_times,
        slowest=slow,
        slowest_median_fraction=stats.median(
            rec[slow] / sum(rec.values()) for rec in trials[0]
        ),
        excluding_slowest=summarize([n for n in names if n != slow]),
        excluding_each={n: summarize([k for k in names if k != n])["speedup"] for n in names},
        geometric_mean_scene_speedup=stats.geometric_mean(summarize([n])["speedup"] for n in names),
        regressions=[n for n in names if summarize([n])["speedup"] < 1],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("published", type=Path)
    p.add_argument("--pairs", type=int, default=5)
    args = p.parse_args()
    print(json.dumps(analyze(args.directory, args.pairs, json.loads(args.published.read_text())), indent=2))
