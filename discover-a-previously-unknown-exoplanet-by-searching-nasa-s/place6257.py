"""Find the best position on the full sky grid after injecting an apparent 210 ppm transit.
The regression is linear at fixed event shape, including the fitted background level.
"""

from pixels6257 import (
    inputs,
    load,
    templates,
    response,
    center,
    clocks,
    fits_for,
    Path,
    np,
    ng,
    grid,
    write,
    csv,
)
import sys


def one(kind, f, cache):
    a = load(f, kind)
    if a is None:
        return
    sec, t, pos, flux, med, x, y, m = a
    per, ep, width = clocks["signal"]
    actual = list(fits_for(a, {"signal": clocks["signal"]}))
    if not actual:
        return
    psf, reg, scatter = templates(med, x, y, m, response(f, center))
    plans = {
        j: (per, ep + offset * per, width)
        for j, offset in enumerate(np.linspace(0.08, 0.92, 64))
    }
    sim = [[] for j in plans]
    for row in fits_for(a, plans):
        sim[row[0]].append(row)

    def stats(obs):
        totals = np.zeros((4, len(grid)))
        for _, _, loss, err in obs:
            w = 1 / np.maximum(err, 0.05 * np.median(err)) ** 2
            sw = w.sum()
            den = (psf**2) @ w - (psf @ w) ** 2 / sw
            # Projecting out a constant sky offset is linear in the loss per pixel.
            z = np.array([loss, 210 * psf[ng], 210 * psf[ng + 1]])
            num = (psf @ (w * (z - (z @ w / sw)[:, None])).T).T
            totals[:3] += num
            totals[3] += den
        return totals

    keep = [stats(v) for v in sim if len(v) == len(actual)]
    if not keep:
        print("no count match", sec, flush=True)
        return
    np.savez(cache, sec=sec, obs=stats(actual), sim=np.array(keep), n=len(actual))
    print(kind, sec, len(keep), flush=True)


def pool(paths):
    blocks = []
    for f in paths:
        with np.load(f) as h:
            blocks.append((int(h["sec"]), h["obs"], h["sim"], int(h["n"])))
    blocks.sort(key=lambda x: x[0])
    assert len(set(q[0] for q in blocks)) == len(blocks)
    observed = sum(b for s, b, a, n in blocks)
    sc = np.maximum(observed[0], 0) ** 2 / observed[3]
    # Verify the binary-location calculation on the two exact catalog positions.
    ref = list(csv.DictReader(open("location6257.csv")))
    ref = [
        float(r["score"])
        for r in ref
        if r["group"] == "both" and r["label"] == "signal"
    ]
    assert np.allclose(sc[ng:], ref)
    q = grid[sc[:ng].argmax()]
    print("observed", q, sc[:ng].max(), sc[ng : ng + 2], flush=True)
    write(
        "map6257.csv",
        [dict(east=x, north=y, score=v) for (x, y), v in zip(grid[:ng], sc[:ng])],
    )
    rng = np.random.default_rng(625714)
    choices = [rng.integers(len(a), size=5000) for s, b, a, n in blocks]
    records = []
    for i in range(0, 5000, 100):
        o = sum(item[2][jj[i : i + 100]] for item, jj in zip(blocks, choices))
        for src, number in [("empty", 0), ("target", 1), ("neighbor", 2)]:
            yy = o[:, 0] + (o[:, number] if number else 0)
            val = np.maximum(yy, 0) ** 2 / o[:, 3]
            ix = np.argmax(val[:, :ng], axis=1)
            for j, v in enumerate(val):
                x, y = grid[ix[j]]
                records.append(
                    dict(
                        rep=i + j,
                        source=src,
                        east=x,
                        north=y,
                        best=v[ix[j]],
                        target=v[ng],
                        neighbor=v[ng + 1],
                    )
                )
    write("placements6257.csv", records)
    out = []
    for src in ["empty", "target", "neighbor"]:
        v = [r for r in records if r["source"] == src]
        x, y, b, h, k = np.array(
            [[r[q] for q in ["east", "north", "best", "target", "neighbor"]] for r in v]
        ).T
        gap = sc[:ng].max() - sc[ng]
        row = dict(
            source=src,
            sectors=len(blocks),
            n=sum(n for _, _, _, n in blocks),
            draws=len(v),
            target_wins=sum(h > k),
            neighbor_wins=sum(k > h),
            reach_margin=sum(h - k >= sc[ng] - sc[ng + 1]),
            reach_power=sum(b >= sc[:ng].max()),
            reach_gap=sum(b - h >= gap),
            reach_distance=sum((np.hypot(x, y) >= np.linalg.norm(q)) & (b > 0)),
            reach_north=sum((y >= q[1]) & (b > 0)),
            boundary=sum((np.maximum(abs(x), abs(y)) == 18) & (b > 0)),
        )
        print(row, flush=True)
        out.append(row)
    write("place_tests6257.csv", out)


if __name__ == "__main__":
    root = Path("place6257")
    root.mkdir(exist_ok=True)
    paths = []
    for kind, f in inputs():
        cache = root / (f.stem + ".npz")
        if not cache.exists():
            one(kind, f, cache)
        if cache.exists():
            paths.append(cache)
    pool(paths)
