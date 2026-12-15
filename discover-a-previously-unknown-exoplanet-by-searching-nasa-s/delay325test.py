"""Compare three fixed early predictions and two diagnostic predictions to earlier photometry."""

import sys

from compact109 import cache, collect
from delay325 import load, np, p, row, width, write
from lateprofile import fits, prepare, sector, standardize

hosts = ["linear", "M26_sdB", "M26_G", "V19_sdB", "V19_G"]
draws = 524288


def assess(times, t, y):
    lo = np.ceil(t[0] * 720)
    grid = np.arange(lo, np.floor(t[-1] * 720) + 1) / 720
    raw = fits(t, y, grid, np.array([width]))
    z = standardize(raw)[0]
    raw = raw[0]
    score = 0.375 * (z[:, 0] + z[:, 1]) + 0.125 * (z[:, 2] + z[:, 3])
    # Same shift for every event and model in each sector.
    n = int(np.ceil(p * 720))
    delta = (np.arange(n) - n // 2) * p / n
    k = np.rint((times[None, :] + delta[:, None]) * 720 - lo).astype(int)
    inside = (k >= 0) & (k < len(grid))
    i = k.clip(0, len(grid) - 1)
    valid = inside & (raw[i, 4] > 0)
    table = np.column_stack([(score[i] * valid).sum(1), valid.sum(1)])
    events = []
    for a in np.flatnonzero(valid[n // 2]):
        j = k[n // 2, a]
        events.append(
            {
                "prediction": times[a],
                "grid": grid[j],
                "pdc": raw[j, 0],
                "sap": raw[j, 1],
                "z": score[j],
                "zc": z[j, 0],
                "zr": z[j, 1],
            }
        )
    return table, events


def trial(mode):
    data = list(load("delay325.csv"))
    maps = []
    events = []
    for name in row["hold"].split():
        s = sector(name)
        if mode == "download":
            cache.mkdir(exist_ok=True)
            collect(name)
        t, y = prepare(name)
        tabs = []
        for host in hosts:
            pred = np.array(
                [
                    float(r["mid"])
                    for r in data
                    if r["host"] == host and int(r["sector"]) == s
                ]
            )
            assert pred[0] < t[0] - p / 2 and pred[-1] > t[-1] + p / 2
            table, ev = assess(pred, t, y)
            tabs.append(table)
            events.extend(dict(sector=s, host=host, **v) for v in ev)
        maps.append(np.stack(tabs, axis=1))
    write("delay325_windows.csv", events)
    rng = np.random.default_rng(32556882)
    total = []
    for start in range(0, draws, 8192):
        shifts = rng.integers(len(maps[0]), size=(len(maps), 8192))
        if start == 0:
            shifts = np.column_stack([np.full(len(maps), len(maps[0]) // 2), shifts])
        a = np.array([m[s] for m, s in zip(maps, shifts)])
        counts = a[:, :, :, 1].sum(0)
        good = (counts >= 4) & ((a[:, :, :, 1] > 0).sum(0) >= 2)
        total.append(
            np.where(good, a[:, :, :, 0].sum(0) / np.sqrt(counts.clip(1)), -1e6)
        )
    scores = np.vstack(total)
    maximum = scores[1:, :3].max(1)
    out = []
    for j, h in enumerate(hosts):
        ev = [v for v in events if v["host"] == h]
        n = len(ev)
        if not n:
            raise RuntimeError("no coverage")

        def zsum(k, ev=ev):
            return sum(v[k] for v in ev) / np.sqrt(len(ev))

        stat = scores[0, j]
        assert stat == -1e6 or abs(stat - zsum("z")) < 1e-5
        pos = sum(min(v["pdc"], v["sap"]) > 0 for v in ev)
        count = int((maximum >= stat).sum()) if j < 3 else -1
        adj = min(1, (1 + count) * 193 * 4 / (1 + draws)) if j < 3 else 1.0
        ok = (
            stat >= 4
            and min(zsum("zr"), zsum("zc")) >= 3.5
            and pos >= 4
            and adj <= 0.05
        )
        out.append(
            {
                "host": h,
                "windows": n,
                "positive": pos,
                "pdc": np.mean([v["pdc"] for v in ev]),
                "sap": np.mean([v["sap"] for v in ev]),
                "stat": stat,
                "corrected": zsum("zc"),
                "raw": zsum("zr"),
                "higher": count,
                "adjusted": adj,
                "passed": int(ok),
            }
        )
        print(h, n, pos, np.round([out[-1]["pdc"], out[-1]["sap"], stat, adj], 3), ok)
    write("delay325_test.csv", out)
    return np.sort(maximum)


if __name__ == "__main__":
    trial("download" if "--download" in sys.argv else "cached")
