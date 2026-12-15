"""Inject copies of the recent median depths at new orbital phases on the older dates."""

from delay325test import (
    assess,
    draws,
    hosts,
    load,
    np,
    p,
    prepare,
    row,
    sector,
    trial,
    width,
    write,
)


def run():
    null = trial("cached")
    data = list(load("delay325.csv"))
    actual = list(load("delay325_test.csv"))
    search = next(
        v
        for v in load("lateaudit.csv")
        if v["tic"] == row["tic"] and v["rank"] == "1" and v["sign"] == "1"
    )
    depths = np.array([float(search[k]) for k in ["median_ppm", "median_raw"]])
    older = [(sector(f), *prepare(f)) for f in row["hold"].split()]
    rng = np.random.default_rng(325)
    offsets = rng.uniform(3 * width, p - 3 * width, 256)
    offsets = np.where(offsets > p / 2, offsets - p, offsets)
    results = []
    for j, h in enumerate(hosts[:3]):
        obs = float(actual[j]["stat"])
        for i, offset in enumerate(offsets):
            ev = []
            sectors = 0
            for s, t, y in older:
                centers = (
                    np.array(
                        [
                            float(r["mid"])
                            for r in data
                            if r["host"] == h and int(r["sector"]) == s
                        ]
                    )
                    + offset
                )
                # A separate copy for every trial. Use original cadence selection.
                u = abs(t[:, None] - centers[None, :]).min(1) / width
                z = y - np.clip((0.5 - u) / 0.18, 0, 1)[:, None] * depths
                _, a = assess(centers, t, z)
                sectors += int(bool(a))
                ev += a
            n = len(ev)
            if n < 4 or sectors < 2:
                continue
            score, zc, zr = [
                sum(v[k] for v in ev) / np.sqrt(n) for k in ["z", "zc", "zr"]
            ]
            pos = sum(min(v["pdc"], v["sap"]) > 0 for v in ev)
            ge = draws - int(np.searchsorted(null, score))
            passed = (
                score >= 4
                and min(zc, zr) >= 3.5
                and pos >= 4
                and (ge + 1) * 193 * 4 / (draws + 1) <= 0.05
            )
            results.append(
                {
                    "host": h,
                    "trial": i,
                    "offset": offset,
                    "n": n,
                    "score": score,
                    "zc": zc,
                    "zr": zr,
                    "pos": pos,
                    "higher": ge,
                    "passed": int(passed),
                }
            )
            if (i + 1) % 64 == 0:
                print(h, i + 1, flush=True)
        a = [r for r in results if r["host"] == h]
        print(
            h,
            len(a),
            sum(v["passed"] for v in a),
            np.percentile([v["score"] for v in a], [5, 50, 95]),
            sum(v["score"] <= obs for v in a),
            flush=True,
        )
        write("delay325_power.csv", results)


if __name__ == "__main__":
    run()
