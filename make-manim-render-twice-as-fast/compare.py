"""Compare two trees in isolated processes. Retain hashes and all timings on disk."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import statistics
import subprocess
import sys
from pathlib import Path

from bench import HOLDOUT, REV, SCENES

HERE = Path(__file__).resolve().parent


def digest(items):
    return hashlib.sha256(json.dumps(items, separators=(",", ":")).encode()).hexdigest()


def verify(a, b):
    if a["mode"] != "verify" or b["mode"] != "verify":
        raise ValueError("Two verification runs required")
    for field in ("versions", "size"):
        if a[field] != b[field]:
            raise ValueError(f"{field} differs")
    if a["scenes"].keys() != b["scenes"].keys() or not a["scenes"]:
        raise ValueError("Mismatched or empty scene list")
    report = {}
    for name, ref in a["scenes"].items():
        test = b["scenes"][name]
        for channel in ("raw", "decoded", "timing"):
            if not ref[channel] or len(ref[channel]) != len(test[channel]):
                raise ValueError(f"{name} {channel} length mismatch")
            for i, (x, y) in enumerate(zip(ref[channel], test[channel], strict=True)):
                if x != y:
                    raise ValueError(
                        f"{name} {channel} mismatch at index {i}: {x} != {y}"
                    )
        if len(ref["raw"]) != len(ref["decoded"]):
            raise ValueError(f"{name} raw vs decoded length mismatch")
        report[name] = {
            "frames": len(ref["raw"]),
            "timing": ref["timing"],
            "raw_digest": digest(ref["raw"]),
            "decoded_digest": digest(ref["decoded"]),
        }
    return report


def compare(base_runs, candidate_runs, checks):
    median = statistics.median
    for r in base_runs + candidate_runs:
        if r["mode"] != "seconds" or list(r["scenes"]) != list(checks):
            raise ValueError("Inconsistent scene lists")
        if (
            r["versions"] != base_runs[0]["versions"]
            or r["size"] != base_runs[0]["size"]
        ):
            raise ValueError("Inconsistent dependencies or video settings")
        if min(r["scenes"].values()) <= 0 or r["total"] != sum(r["scenes"].values()):
            raise ValueError("Invalid timer records")
    rows = {}
    for name in checks:
        base = [r["scenes"][name] for r in base_runs]
        candidate = [r["scenes"][name] for r in candidate_runs]
        rows[name] = {
            **checks[name],
            "base_s": base,
            "candidate_s": candidate,
            "speedup": median(base) / median(candidate),
        }
    totals = [[r["total"] for r in runs] for runs in (base_runs, candidate_runs)]
    return {
        "upstream": REV,
        "versions": base_runs[0]["versions"],
        "size": base_runs[0]["size"],
        "frames": sum(row["frames"] for row in rows.values()),
        "baseline_s": totals[0],
        "candidate_s": totals[1],
        "speedup": median(totals[0]) / median(totals[1]),
        "scenes": rows,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--rounds", type=int, default=3)
    selection = p.add_mutually_exclusive_group()
    selection.add_argument(
        "--scenes", nargs="+", choices=SCENES + HOLDOUT, default=SCENES
    )
    selection.add_argument(
        "--holdout",
        action="store_true",
        help="15 supplementary examples (TeX required)",
    )
    p.add_argument("--size", nargs=3, default=(854, 480, 15), type=int)
    args = p.parse_args()
    if args.holdout:
        args.scenes = HOLDOUT
    if args.rounds < 1 or len(set(args.scenes)) != len(args.scenes):
        p.error("Use positive rounds and distinct scene names")
    args.out.mkdir(parents=True, exist_ok=False)
    env = dict(
        os.environ,
        PYTHONHASHSEED="0",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    trees = {"base": args.base.resolve(), "candidate": args.candidate.resolve()}
    if trees["base"] == trees["candidate"]:
        p.error("Use separate checkouts")
    rev = subprocess.check_output(
        ["git", "-C", trees["base"], "rev-parse", "HEAD"], text=True
    ).strip()
    if (
        rev != REV
        or subprocess.run(
            ["git", "-C", trees["base"], "diff", "--quiet", "HEAD", "--", "manim"],
            check=False,
        ).returncode
    ):
        p.error("Baseline must be a clean release checkout")

    def run(label, index):
        path = (args.out / f"{label}-{index}.json").resolve()
        flags = ["--verify"] if index == "verify" else []
        print(f"\n{label} {index}", flush=True)
        subprocess.run(
            [
                sys.executable,
                HERE / "bench.py",
                trees[label],
                trees["base"],
                path,
                "--size",
                *map(str, args.size),
                "--scenes",
                *args.scenes,
                *flags,
            ],
            check=True,
            env=env,
            cwd=args.out,
        )
        return json.loads(path.read_text())

    ref, test = run("base", "verify"), run("candidate", "verify")
    checks = verify(ref, test)
    if ref["packets"] != test["packets"]:
        raise ValueError(
            "Encoded video packets differ despite equivalent decoded output"
        )
    for name in checks:
        checks[name]["packet_digest"] = ref["packets"][name]
    print(
        "Identical frames and timing:",
        sum(v["frames"] for v in checks.values()),
        flush=True,
    )
    times = {key: [] for key in trees}
    for i in range(args.rounds):
        for key in list(trees)[:: (-1 if i % 2 else 1)]:
            result = run(key, i + 1)
            if result["versions"] != ref["versions"] or result["size"] != ref["size"]:
                raise ValueError("Verification and timing environment differ")
            if result["packets"] != ref["packets"]:
                different = [
                    n for n in checks if result["packets"][n] != ref["packets"][n]
                ]
                raise ValueError(
                    f"Timed output differs from verified stream: {different}"
                )
            times[key].append(result)
        # Keep a complete-pair checkpoint for long high-resolution runs.
        partial = compare(times["base"], times["candidate"], checks)
        partial["completed_pairs"] = i + 1
        partial["planned_pairs"] = args.rounds
        (args.out / "checkpoint.json").write_text(json.dumps(partial, indent=2) + "\n")
    report = compare(times["base"], times["candidate"], checks)
    (args.out / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
    for name, row in report["scenes"].items():
        print(f"{name:32} {row['speedup']:.3f}x")
    print(f"Median total speedup: {report['speedup']:.3f}x")


if __name__ == "__main__":
    main()
