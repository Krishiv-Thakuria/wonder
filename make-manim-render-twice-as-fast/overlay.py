"""Measure fresh processes with and without the standalone compositing patch."""

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

from bench import REV, render
from compare import compare, verify

HERE = Path(__file__).resolve()
COMMIT = "1153258e521a18406be97ba6ab7d6a7930cb3b06"


def run(tree, output, check):
    import platform

    sys.path.insert(0, str(tree))
    import av
    import cairo
    import manim
    import numpy as np
    import PIL
    from overlay_scenes import CLASSES

    if Path(manim.__file__).resolve() != tree / "manim/__init__.py":
        raise RuntimeError("Wrong Manim path")
    size = (854, 480, 15)
    records, streams = {}, {}
    for scene in CLASSES:
        name = scene.__name__
        result, streams[name] = render(scene, check, *size)
        records[name] = result
        if check:
            if len(result["raw"]) != 45 or len(set(result["raw"])) < 25:
                raise ValueError(f"Empty, static or truncated animation: {name}")
        print(name, "verified" if check else round(result, 4), flush=True)
    data = dict(
        mode="verify" if check else "seconds", size=size,
        scenes=records, packets=streams,
        versions=dict(platform=sys.platform, arch=platform.machine(), cores=os.cpu_count(),
                      python=platform.python_version(), cairo=cairo.cairo_version_string(),
                      pillow=PIL.__version__, numpy=np.__version__, av=av.__version__),
    )
    if not check:
        data["total"] = sum(records.values())
    output.write_text(json.dumps(data, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("release", type=Path)
    parser.add_argument("fork", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--pairs", default=3, type=int)
    args = parser.parse_args()
    if args.pairs < 1:
        parser.error("At least one pair required")
    trees = [args.release.resolve(), args.fork.resolve()]
    for tree, expected in zip(trees, [REV, COMMIT], strict=True):
        git = ["git", "-C", tree]
        actual = subprocess.check_output(git + ["rev-parse", "HEAD"], text=True).strip()
        if actual != expected:
            raise RuntimeError("Unexpected revision")
        subprocess.run(git + ["diff", "--quiet", "HEAD", "--", "manim"], check=True)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, PYTHONHASHSEED="0", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", OMP_NUM_THREADS="1")

    def worker(index, trial):
        path = out / f"{index}-{trial}.json"
        subprocess.run([sys.executable, HERE, "_run", trees[index], path, str(trial)],
                       cwd=out, check=True, env=env)
        return json.loads(path.read_text())

    a, b = (worker(i, "verify") for i in range(2))
    checks = verify(a, b)
    if a["packets"] != b["packets"]:
        raise ValueError("Verified videos differ")
    for name, row in checks.items():
        row["packet_digest"] = a["packets"][name]
    times = [[], []]
    for trial in range(args.pairs):
        for i in (trial % 2, 1 - trial % 2):
            result = worker(i, trial)
            for key in ("versions", "size", "packets"):
                if result[key] != a[key]:
                    raise ValueError(f"Changed {key} in trial {trial}")
            times[i].append(result)
        report = compare(*times, checks)
        report.update(fork=COMMIT, completed_pairs=trial + 1, planned_pairs=args.pairs)
        (out / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
        print("Median total speedup:", report["speedup"], flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["_run"]:
        run(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4] == "verify")
    else:
        main()
