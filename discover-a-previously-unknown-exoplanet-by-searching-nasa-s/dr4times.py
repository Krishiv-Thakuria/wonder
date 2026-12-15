"""Count predicted eclipses at Gaia dates without selecting any visit by its flux."""

import numpy as np
from beatlist import read, write
from pairtiming import extrapolate
from pairscore import choose

periods = {
    "1438": (2.461786288590368, 2668.781903926076, 1.92),
    "6257": (11.6676817, 2725.00092, 4.84),
    "cont": (1.04918, 1354.72, 1.43256),
}


def evaluate(star, t, shapes):
    p, e, d = periods[star[:4]]
    dt = ((t - e + p / 2) % p - p / 2) * 24
    res = dict(dt=dt, inside=int(abs(dt) <= d / 2), core=int(abs(dt) <= d / 4))
    if star.startswith("6257"):
        for c, r in enumerate(shapes):
            n, dx, loss = extrapolate(t, r, float(r["t0"]), float(r["drift"]))
            res["offset" + str(c)] = dx
            res["percent" + str(c)] = loss
    else:
        res.update(offset0=np.nan, percent0=np.nan, offset1=np.nan, percent1=np.nan)
    return res


def schedule():
    obs = read("dr4flux.csv")
    shapes = [choose(c, "all") for c in (0, 1)]
    visits = []
    for star in dict.fromkeys(x["star"] for x in obs):
        events = []
        for r in obs:
            if r["star"] != star:
                continue
            t = float(r["g_obs_time"])
            if not np.isfinite(t):
                continue
            events.append(
                dict(
                    star=star,
                    transit_id=r["transit_id"],
                    btjd=t,
                    **evaluate(star, t, shapes),
                )
            )
        visits.extend(events)
        print(
            star,
            len(events),
            "inside",
            sum(e["inside"] for e in events),
            "core",
            sum(e["core"] for e in events),
            "closest",
            round(min(abs(e["dt"]) for e in events), 3),
        )
        if star.startswith("6257"):
            print(
                "deepest loss",
                [round(max(e["percent" + str(c)] for e in events), 2) for c in (0, 1)],
            )
    write("dr4times.csv", visits)


if __name__ == "__main__":
    schedule()
