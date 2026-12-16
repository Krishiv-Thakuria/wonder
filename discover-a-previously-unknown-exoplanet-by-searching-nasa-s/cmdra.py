"""Two-minute observations of the CM Draconis pair, excluding overlapping WD experiments."""

from compact109 import Path, base, collect, cache, load, read, write, sector, np, sys


def plan(mode):
    assert mode in ("search", "test")
    rows = read(base / "cmdra_files.csv")
    assert len(rows) == 25 and all(int(v["sector"]) == sector(v["name"]) for v in rows)
    return [r for r in rows if r["set"] == mode]


def fetch(mode):
    if mode == "test":
        assert (base / "cmdra_predictions.csv").exists()
    cache.mkdir(exist_ok=True)
    out = []
    for r in plan(mode):
        sha, n = collect(r["name"])
        out.append(dict(**r, sha=sha, n=n))
        print(r["sector"], n, flush=True)
    write("cmdra_" + mode + ".csv", out)


if __name__ == "__main__":
    fetch(sys.argv[1])
