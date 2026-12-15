"""Repeat the small-star search after fitting stellar variations."""

import sys
import time
from pathlib import Path
from unittest.mock import patch

import latealias
from compact109 import cache
from lateclean import actual, fake, merit, prepared, read, write
from latehistory import score


def keep(rows, events):
    keys = {(int(r["rank"]), int(r["sign"])) for r in rows}
    return [r for r in events if (int(r["rank"]), int(r["sign"])) in keys]


def run(mode, watch):
    assert mode in ("train", "test", "control")
    folder = Path("again_" + mode)
    folder.mkdir(exist_ok=True)
    sample = read("latestars.csv")
    assert len(sample) == 193
    if mode == "test":
        forecasts = read("again_train.csv")
        assert {v["tic"] for v in sample} == {r["tic"] for r in forecasts}
    if mode == "control":
        sample = sample[1::4]
    while True:
        missing = 0
        for i, v in enumerate(sample):
            label = v["tic"]
            path = folder / (label + ".csv")
            if path.exists():
                continue
            files = v["hold" if mode == "test" else "search"].split()
            if not all((cache / (f + ".npz")).exists() for f in files):
                missing += 1
                continue
            start = time.monotonic()
            if mode == "control":
                rows = [
                    fake(v, scale, waves, waves)
                    for scale, waves in [(1, True), (0.5, False), (0.5, True)]
                ]
                check = [r["rank"] for r in rows]
            else:
                if mode == "train":
                    rows, logs, events = actual(v)
                    check = [
                        round(max(merit(r) for r in rows if r["sign"] == s), 2)
                        for s in (1, -1)
                    ]
                else:
                    selected = [r for r in forecasts if r["tic"] == label]
                    with (
                        prepared(v, files) as logs,
                        patch.object(latealias, "prepare", latealias_prepare()),
                    ):
                        rows, events = score(v, selected, 2 * len(sample))
                    check = [
                        round(max(r["stat"] for r in rows), 2),
                        sum(r["passed"] for r in rows),
                    ]
                write(path.with_suffix(".log"), logs)
                if events:
                    write(path.with_suffix(".events"), keep(rows, events))
            write(path, rows)
            print(i, label, *check, round(time.monotonic() - start, 2), flush=True)
        if not missing:
            break
        if not watch:
            raise RuntimeError(f"Missing inputs for {missing} stars")
        time.sleep(45)
    for ext, tag in (
        [(".csv", "")]
        if mode == "control"
        else [(".csv", ""), (".log", "_log"), (".events", "_events")]
    ):
        combined = []
        for v in sample:
            path = folder / (v["tic"] + ext)
            if ext != ".events" or path.exists():
                combined.extend(read(path))
        write("again_" + mode + tag + ".csv", combined)
        print(mode, tag, len(combined), flush=True)


def latealias_prepare():
    import lateprofile

    return lateprofile.prepare


if __name__ == "__main__":
    run(sys.argv[1], "--watch" in sys.argv)
