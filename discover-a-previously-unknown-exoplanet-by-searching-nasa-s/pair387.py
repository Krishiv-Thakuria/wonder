"""Where do the repeating dips and brightenings fall in the refitted orbit?"""

from paircheck import np, raw, systems, param, prepare, compare, rows, write, ident
from pairclock import fold, distance, free_center
from twinclean import centered


def run():
    tic = "387544749"
    v = next(r for r in systems(2) if r["tic"] == tic)
    star, preds, reg = param(2)
    held = {ident(r): r for r in rows("pairheld2.csv")}
    original = star[tic]
    learn = raw(v, "train")
    _, g, clock, _ = fold(v, learn)
    write("pair387clock.csv", clock)
    assert len(clock) == 8 and abs(g["pb"] - 2.81869208) < 1e-6
    out = []
    events = []
    points = []
    for mode in ["train", "test"]:
        obs = raw(v, mode)
        old, _ = prepare(v, original, obs)
        new, _ = prepare(v, g, obs)
        for s, t, y in obs:
            x, z, dep = free_center(v, t, y)
            tm = v["e"] + (np.rint(x - z) + z) * v["p"]
            points.append(
                dict(
                    mode=mode,
                    sector=s,
                    depth=dep,
                    old_min=distance(tm, original) * original["pb"] * 1440,
                    new_min=distance(tm, g) * g["pb"] * 1440,
                )
            )
        for r in preds:
            if r["tic"] != tic or r["kind"] != "fixed" or int(r["rank"]) > 2:
                continue
            p, e = float(r["p"]), float(r["e"])
            before, ev, _ = compare(old, original, r, None)
            after, _, _ = compare(new, g, r, None)
            np.testing.assert_allclose(
                before["score"],
                float((reg if mode == "train" else held)[ident(r)]["score"]),
            )
            masked = n = 0
            for a in ev:
                center = e + p * a["cycle"]
                t = next(q[1] for q in old if q[0] == a["sector"])
                use = t[(t >= a["first"]) & (t <= a["last"])]
                assert len(use) == a["n"]
                removed = sum(distance(use, g) <= g["mask"])
                masked += removed
                n += len(use)
                phase = (center - g["ep"]) / g["pb"]
                offset = centered(2 * phase) * g["pb"] * 720
                events.append(
                    dict(mode=mode, **a, from_center_min=offset, masked=removed)
                )
            out.append(
                dict(
                    mode=mode,
                    sign=r["sign"],
                    rank=r["rank"],
                    p=p,
                    multiple=p / g["pb"],
                    old_score=before["score"],
                    old_samples=n,
                    masked=masked,
                    new_samples=after["samples"],
                    new_score=after["score"],
                )
            )
            print(
                mode,
                r["sign"],
                r["rank"],
                round(p / g["pb"], 6),
                round(before["score"], 2),
                masked,
                n,
                after["samples"],
                after["score"],
            )
    write("pair387.csv", out)
    write("pair387parts.csv", events)
    write("pair387visits.csv", points)


if __name__ == "__main__":
    run()
