"""Find multi-candidate systems outside previous surveys. Download only requested TESS sectors."""

from choose109 import choose, base, sector, read, write
from compact109 import collect, cache
from pathlib import Path
import sys, requests, time


def sample():
    excluded = {
        r["tic"]
        for f in [
            "twohosts.csv",
            "backhosts.csv",
            "sample109.csv",
            "cheopsfields.csv",
            "trojanfiles_tess.csv",
        ]
        for r in read(base / f)
    }
    rows = [r for r in choose() if r["tic"] not in excluded and r["small"] >= 2]
    assert len(rows) == len({r["tic"] for r in rows})
    write("planestars.csv", rows)
    for part in ("train", "test"):
        print(part, len(rows), sum(len(v[part].split()) for v in rows))


def fields():
    rows = read(
        "planestars.csv" if Path("planestars.csv").exists() else base / "planestars.csv"
    )
    for r in rows:
        ff = sorted(r["train"].split() + r["test"].split())
        assert len(set(ff)) == len(ff) == int(r["n"]) and ff[1::3] == r["test"].split()
        assert int(r["small"]) >= 2 and int(r["n"]) >= 10
        assert all(int(f.split("-")[2]) == int(r["tic"]) for f in ff)
    return rows


def get(part):
    assert part in ("train", "test")
    cache.mkdir(exist_ok=True)
    out = []
    for v in fields():
        for f in v[part].split():
            for turn in range(3):
                try:
                    sha, n = collect(f)
                    break
                except (
                    requests.RequestException,
                    ValueError,
                    AssertionError,
                    OSError,
                ) as exc:
                    print("retry", f, type(exc).__name__, flush=True)
                    time.sleep(12 * (turn + 1))
            else:
                sha, n = "missing", 0
            out.append(dict(tic=v["tic"], sector=sector(f), name=f, sha=sha, n=n))
            print(len(out), v["tic"], sector(f), n, flush=True)
        write("planefiles_" + part + ".csv", out)
    print(part, len(out), sum(r["n"] for r in out), flush=True)
    assert all(r["sha"] != "missing" for r in out)


if __name__ == "__main__":
    if "--select" in sys.argv:
        sample()
    elif len(sys.argv) > 1:
        get(sys.argv[1])
    else:
        print(len(fields()), "fields")
