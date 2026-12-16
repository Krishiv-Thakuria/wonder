"""Find outer orbits with durations predicted from compact Kepler systems."""

from rimselect import source, prefix, targets, np, Path, write, sys, axis
from insidesearch import (
    series,
    match,
    competing,
    remove,
    score,
    parts,
    summarize,
    profile,
    exposure,
    subprocess,
)
from suncheck import bins, summ
from collections import defaultdict


def duration(star, period):
    # At a large predicted impact parameter, allow a mildly different plane.
    inner, rho, b = [float(star[i]) for i in ["p", "rho", "b"]]
    a = axis(period, rho)
    outside = b * (period / inner) ** (2 / 3)
    limited = np.minimum(0.82, outside)
    h = period / np.pi * np.arcsin(np.sqrt((1.0 - limited**2) / (a * a - limited**2)))
    return h, outside


def coarse(a, star):
    start = min(v[1][0] for v in a)
    span = max(v[1][-1] for v in a) - start
    n = 1 + round(span / exposure)
    ip = float(star["p"])
    lo, hi = 1.2 * ip, min(5.0 * ip, 18.0)
    # Integrate in log period with the period step set by predicted duration.
    u = np.linspace(np.log(lo), np.log(hi), 12001)
    step = 0.40 * np.maximum(duration(star, np.exp(u))[0], 1.65 * exposure) / span
    count = np.r_[0, (np.diff(u) / step[:-1]).cumsum()]
    p = np.exp(np.interp(np.arange(0.0, count[-1]), count, u))
    duration0, b = duration(star, p)
    width = np.clip(2 * np.floor(0.5 * duration0 / exposure).astype(int) + 1, 1, 21)
    levels, index = np.unique(width, return_inverse=True)
    bank = np.stack([profile(a, int(w), start, n) for w in levels])
    rows = np.column_stack([p / exposure, index]).astype("f8")
    head = np.array(
        [n, len(bank), len(p), 10, int(np.ceil(rows[:, 0].max()))], dtype="i4"
    )
    output = subprocess.run(
        ["./phase109"],
        input=head.tobytes() + bank.tobytes() + rows.tobytes(),
        stdout=subprocess.PIPE,
        check=True,
    )
    scores = np.frombuffer(output.stdout, dtype="f8").reshape(-1, 2, 3)
    return start, span, p, duration0, b, scores


def exact(a, star, seed, span):
    per = seed["seed_p"]
    w = seed["seed_width"]
    epoch = seed["seed_e"]
    best = None
    for drift in [-0.36, -0.18, 0.0, 0.18, 0.36]:
        p = per * (1 + drift * w / span)
        d = duration(star, p)[0]
        # Offset both ways to account for rounding in the screening filter.
        ix = np.arange(
            -round(0.82 * max(w, exposure) * bins / p),
            round(0.82 * max(w, exposure) * bins / p) + 1,
        )
        g, _ = parts(a, dict(p=p, e=epoch, width=d), seed["sign"])
        bank = g[:, :, ix % bins]
        z = summ(bank)
        j = z.argmax()
        if best is None or z[j] > best["stat"]:
            best = dict(
                **seed,
                p=p,
                e=epoch + p * ix[j] / bins,
                width=d,
                **summarize(bank[:, :, j : j + 1]),
            )
    m, power = competing(a, best)
    best.update(harmonic=m, power=power, residual=score(remove(a, best, m), best))
    return best


def search(a, star):
    start, span, p, d, b, out = coarse(a, star)
    rows = []
    for j, sign in enumerate([1, -1]):
        used = []
        for i in np.argsort(-out[:, j, 0]):
            # Allow integer period ratios with the inner star's catalog transit.
            if match(p[i], used):
                continue
            z, h, n = out[i, j]
            t = start + h * exposure
            t += round((start + span / 2 - t) / p[i]) * p[i]
            seed = dict(
                kic=star["kic"],
                rank=len(used) + 1,
                sign=sign,
                z=z,
                ncycle=int(n),
                seed_p=p[i],
                seed_e=t,
                seed_width=d[i],
                strict_impact=b[i],
                trials=len(p),
            )
            rows.append(exact(a, star, seed, span))
            used.append(p[i])
            if len(used) == 4:
                break
    assert len(rows) == 8
    return rows


def group(b, mode):
    x = defaultdict(list)
    for r in source(prefix(b) + mode + ".csv"):
        x[r["kic"]].append(r)
    return x


def run(b, partial=False):
    out = []
    folder = Path("rimcache")
    folder.mkdir(exist_ok=True)
    db = group(b, "train")
    table = group(b, "index")
    for r in targets(b):
        k = r["kic"]
        if k not in db:
            continue
        assert len(table[k]) >= 13 and len(db[k]) == sum(
            v["sample"] == "train" for v in table[k]
        )
        file = folder / (k + ".csv")
        if not file.is_file():
            a = series(db[k], r)
            if len(a) < 5:
                print("skip", k, flush=True)
                continue
            v = search(a, r)
            write(str(file), v)
            print(k, len(a), round(v[0]["z"], 2), round(v[4]["z"], 2), flush=True)
        out += source(str(file))
    if not partial:
        write(prefix(b) + "pred.csv", out)
    print(len(out), "forecasts", flush=True)


if __name__ == "__main__":
    run(int(sys.argv[1]), "--partial" in sys.argv)
