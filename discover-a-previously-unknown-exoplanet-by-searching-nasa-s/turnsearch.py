"""Search all four years or only part of Kepler's baseline for short transit chords."""

from raysearch import (
    exposure,
    profile,
    refine,
    np,
    match,
    subprocess,
    write,
    time,
    Path,
    source,
    sys,
)
from sunrise import clean, readcurve
from functools import lru_cache
from collections import defaultdict

periods = {"early": (0, 8), "middle": (4, 13), "late": (9, 17), "whole": (0, 17)}


@lru_cache(maxsize=1)
def masks():
    cat = defaultdict(list)
    obs = defaultdict(dict)
    for r in source("turnmask.csv"):
        cat[r["kic"]].append(r)
    for r in source("turntimes.csv"):
        obs[r["koi"]][int(r["cycle"])] = float(r["measured"])
    return cat, obs


def keep(t, cat, obs):
    ok = np.ones(len(t), bool)
    for v in cat:
        p, e, d = [float(v[k]) for k in ("p", "t", "dur")]
        half = min(0.18 * p, 1.05 * d / 24 + exposure)
        n = np.rint((t - e) / p).astype(int)
        tt = e + n * p
        ok &= abs(t - tt) > half
        centers = obs[v["koi"]]
        if len(n) and centers:
            rng = np.arange(n[0], n[-1] + 1)
            shifts = np.array([centers.get(j, e + j * p) for j in rng])
            ok &= abs(t - shifts[n - n[0]]) > half
        if v["ttv"][1] == "1" or v["ttv"][-1] in "89":
            # Extend the masks on events without usable timings.
            extra = np.array([j not in centers for j in n])
            ok &= (~extra) | (abs(t - tt) > min(0.18 * p, 1.65 * d / 24 + 2 * exposure))
    return ok


def light(k, files, plant=None):
    cat, obs = masks()
    a = []
    for v in files:
        t, y = readcurve(v)
        q = int(v["q"])
        if not len(t):
            continue
        g = keep(t, cat[k], obs)
        if g.sum() < 150:
            continue
        if plant is not None:
            y = y * (1 - plant(q, t)[:, None] * 1.0e-6)
        h = clean(t[g], y[g], [])
        if (
            h is None
            or len(h[0]) < 150
            or np.any(h[2] <= 0)
            or not np.isfinite(h[2]).all()
        ):
            continue
        u, z, sd = h
        a.append((q, u, np.clip(z, -6 * sd, 6 * sd), sd))
    return a


def portion(a, mode):
    lo, hi = periods[mode]
    return [v for v in a if lo <= v[0] <= hi]


def coarse(a, rho):
    origin = min(v[1][0] for v in a)
    span = max(v[1][-1] for v in a) - origin
    n = round(span / exposure) + 1
    models = []
    # Use roughly half the central transit duration for a circular orbit.
    limits = (np.arange(2, 9, 2) * exposure / 0.038) ** 3 * rho / 1.408
    for w, lo, hi in zip([1, 3, 5, 7, 9], np.r_[0, limits], np.r_[limits, 40]):
        lo = max(0.95, lo)
        hi = min(24.0, hi)
        if lo >= hi:
            continue
        ps = np.exp(
            np.arange(np.log(lo), np.log(hi), 0.55 * max(w, 1.65) * exposure / span)
        )
        models.append((w, ps))
    widths = np.array([w for w, ps in models])
    bank = np.stack([profile(a, w, origin, n) for w in widths])
    rows = np.vstack(
        [
            np.column_stack([p / exposure, np.full(len(p), j)])
            for j, (w, p) in enumerate(models)
        ]
    )
    head = np.array(
        [n, len(bank), len(rows), 8, int(np.ceil(rows[:, 0].max()))], dtype="i4"
    )
    out = subprocess.run(
        ["./phase109"],
        input=head.tobytes() + bank.tobytes() + rows.tobytes(),
        stdout=subprocess.PIPE,
        check=True,
    )
    rank = np.frombuffer(out.stdout, dtype="f8").reshape((-1, 2, 3))
    return (
        origin,
        span,
        widths[rows[:, 1].astype(int)] * exposure,
        rows[:, 0] * exposure,
        rank,
    )


def proposals(k, a, mode):
    subset = portion(a, mode)
    if len(subset) < 4:
        return []
    cat = masks()[0][k]
    known = [float(r["p"]) for r in cat]
    origin, span, w, p, out = coarse(subset, float(cat[0]["rho"]))
    rows = []
    for i, sgn in enumerate([1, -1]):
        used = []
        for h in np.argsort(-out[:, i, 0]):
            if match(p[h], known + used):
                continue
            score, offset, n = out[h, i]
            center = origin + offset * exposure
            center += round((origin + span / 2 - center) / p[h]) * p[h]
            seed = dict(
                kic=k,
                mode=mode,
                sign=sgn,
                rank=len(used) + 1,
                z=score,
                ncycle=int(n),
                seed_e=center,
                seed_p=p[h],
                seed_width=w[h],
                trials=len(p),
            )
            r = refine(subset, span, seed)
            used.append(p[h])
            rows.append(r)
            if len(used) >= 3:
                break
    assert len(rows) == 6
    return rows


def analyze(k, files):
    a = light(k, files)
    start = time.monotonic()
    out = []
    for mode in periods:
        choices = proposals(k, a, mode)
        out.extend(choices)
        if choices:
            print(
                k,
                mode,
                round(time.monotonic() - start, 1),
                np.round(
                    [
                        max(r["stat"] for r in choices if r["sign"] == s)
                        for s in (1, -1)
                    ],
                    2,
                ),
                flush=True,
            )
    return out


def fields(mode):
    groups = defaultdict(list)
    for v in source("turn" + mode + ".csv"):
        groups[v["kic"]].append(v)
    return groups


def run():
    cache = Path("pick")
    cache.mkdir(exist_ok=True)
    ans = []
    for k, files in fields("train").items():
        f = cache / (k + ".csv")
        if not f.exists():
            result = analyze(k, files)
            if result:
                write(f, result)
        if f.exists():
            ans.extend(source(f))
        if "--one" in sys.argv:
            break
    if "--partial" not in sys.argv and "--one" not in sys.argv:
        write("turnpred.csv", ans)
    print("predictions", len(ans), flush=True)


if __name__ == "__main__":
    run()
