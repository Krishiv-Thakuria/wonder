"""Pick up to four specific reflex waves per well-sampled radio pulsar."""

from hashlib import sha256
from pathlib import Path

from scipy.optimize import minimize_scalar

from pulsemodel import (
    bank,
    candidates,
    mass_scale,
    model,
    np,
    permitted,
    project,
    read,
    records,
    wave,
    write,
)


def search(data, raw, info):
    t, w, q, z, mhz = data
    span = float(info["early_span"])
    grid = np.arange(1 / 650, 1 / 22, 1 / (14 * span))
    grid = grid[permitted(grid, info)]
    if len(grid) == 0:
        return []

    def quality(f):
        a, c, d = bank(data, f)
        return a, c, d

    power = np.concatenate(
        [quality(grid[j : j + 256])[0] for j in range(0, len(grid), 256)]
    )
    solutions = []
    free = np.ones(len(grid), bool)
    while free.any() and len(solutions) < 4:
        i = np.argmax(np.where(free, power, -np.inf))
        f = grid[i]
        low = max(f - 1 / (14 * span), 1 / 650)
        high = min(f + 1 / (14 * span), 1 / 22)
        if permitted(low, info) and permitted(high, info):
            ft = minimize_scalar(
                lambda x: -quality(x)[0][0],
                bounds=(low, high),
                method="bounded",
                options={"xatol": 1.0e-13},
            ).x
            if permitted(ft, info):
                f = ft
        free &= np.abs(grid - f) > 1.6 / span
        a, c, d = (arr[0] for arr in quality(f))
        g = project(w * wave(t, f, c, d), q)
        if np.sum(g * g) < 1.0e-12:
            continue
        amp = np.hypot(c, d)
        frac = raw @ g / (g @ g)
        contributions = np.array(
            [z[u] @ g[u] for u in np.array_split(np.arange(len(t)), 3)]
        ) / (g @ g)
        b = np.floor(t / 90.0).astype(int)
        parts = np.bincount(b - b.min(), weights=z * g)
        assert abs(g @ z / (g @ g) - 1) < 1e-6
        solutions.append(
            dict(
                name=info["name"],
                rank=len(solutions) + 1,
                period=1 / f,
                cos=c,
                sin=d,
                amplitude_us=amp,
                reference_earth=mass_scale(1 / f, amp),
                power=a,
                raw_scale=frac,
                early=contributions[0],
                mid=contributions[1],
                end=contributions[2],
                after_best=1 - max(parts) / (g @ g),
                df=len(t) - q.shape[1],
            )
        )
    return solutions


def run():
    d = records("pulseearly.csv")
    pool = []
    coverage = []
    for r in read("pulseinfo.csv"):
        k = r["name"]
        rows = d[k]
        assert len(rows) == int(r["early_rows"])
        assert all(np.floor(float(v["t"]) + 56000.5) < int(r["split"]) for v in rows)
        x = []
        if candidates(r):
            data, raw = model(rows, r)
            x = search(data, raw, r)
            pool += x
        coverage.append(dict(name=k, enough=int(candidates(r)), predictions=len(x)))
    write("pulsepred.csv", pool)
    write("pulsecoverage.csv", coverage)
    print(
        len(pool),
        len(set(x["name"] for x in pool)),
        sha256(Path("pulsepred.csv").read_bytes()).hexdigest(),
    )
    for x in sorted(pool, key=lambda r: -r["power"])[:8]:
        print(
            x["name"],
            x["rank"],
            np.round(
                [
                    x[h]
                    for h in (
                        "period",
                        "amplitude_us",
                        "reference_earth",
                        "power",
                        "raw_scale",
                        "early",
                        "mid",
                        "end",
                    )
                ],
                6,
            ),
        )


if __name__ == "__main__":
    run()
