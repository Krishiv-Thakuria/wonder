"""Find 2.4–48 day signals by first voting on time-local dips of plausible duration."""

import subprocess
from scipy.stats import median_abs_deviation as mad
from sunrise import manifests, stars, series, write, np, duration, exposure, Path
from suncheck import parts, bins, summ, summarize
from sunpredict import match
from dawnload import sys, source, read, time


def profile(a, w, origin, n):
    # Standardize within quarters. A one-sided outburst cannot supply a
    # large positive score if it is confined to the far baseline.
    z = np.zeros(n, dtype=np.float32)
    # Kepler exposure centered, positive window has odd length.
    half = w // 2
    for q, t, y, sig in a:
        i = np.rint((t - origin) / exposure).astype(int)
        g = np.zeros((i[-1] - i[0] + 1, 3))
        j = i - i[0]
        # Barycentric timestamps can place two adjacent points in one cell.
        np.add.at(g, j, np.column_stack([np.ones(len(i)), -y / sig]))
        acc = np.concatenate([np.zeros((1, 3)), g.cumsum(0)])
        b = np.arange(len(g))
        box = acc[np.minimum(b + half + 1, len(g))] - acc[np.maximum(b - half, 0)]
        cnt = box[:, 0]
        ok = cnt >= 0.62 * w
        if ok.sum() < 50:
            continue
        trial = (box[:, 1] + box[:, 2]) * 0.5 / np.sqrt(np.maximum(cnt, 1))
        m = np.median(trial[ok])
        sc = mad(trial[ok], scale="normal")
        if sc <= 0:
            continue
        z[i[0] + b[ok]] = np.clip((trial[ok] - m) / sc, -5, 5)
    return z


def coarse(a, rho):
    origin = min(r[1][0] for r in a)
    span = max(r[1][-1] for r in a) - origin
    n = round(span / exposure) + 1
    h = np.arange(3, 20, 2)
    # Geometric boundaries between neighboring representative widths.
    edge = (np.arange(4, 19, 2) * exposure / 0.060) ** 3 * rho / 1.408
    windows = []
    for w, lo, hi in zip(h, np.r_[0, edge], np.r_[edge, 50]):
        low = max(2.4, lo)
        high = min(48.0, hi)
        if low >= high:
            continue
        p = np.exp(np.arange(np.log(low), np.log(high), 0.46 * w * exposure / span))
        windows.append((w, p))
    wc = np.array([v[0] for v in windows])
    bank = np.stack([profile(a, w, origin, n) for w in wc])
    rows = np.vstack(
        [
            np.column_stack([p / exposure, np.full(len(p), j)])
            for j, (w, p) in enumerate(windows)
        ]
    )
    head = np.array(
        [n, len(bank), len(rows), 7, int(np.ceil(rows[:, 0].max()))], dtype="i4"
    )
    raw = subprocess.run(
        ["./phase109"],
        input=head.tobytes() + bank.tobytes() + rows.tobytes(),
        stdout=subprocess.PIPE,
        check=True,
    )
    out = np.frombuffer(raw.stdout, dtype="f8").reshape((-1, 2, 3))
    return (
        origin,
        span,
        wc[rows[:, 1].astype(int)] * exposure,
        rows[:, 0] * exposure,
        out,
    )


def refine(a, span, seed):
    best = None
    e, p, w = (seed[k] for k in ["seed_e", "seed_p", "seed_width"])
    for drift in [-0.36, -0.18, 0, 0.18, 0.36]:
        per = p * (1 + drift * w / span)
        for f in [0.72, 1.0, 1.28]:
            d = w * f
            g, _ = parts(a, dict(p=per, e=e, width=d), seed["sign"])
            ix = np.arange(
                -round(0.62 * w * bins / per), round(0.62 * w * bins / per) + 1
            )
            bank = g[:, :, ix % bins]
            scores = summ(bank)
            i = scores.argmax()
            if best is None or scores[i] > best["stat"]:
                best = dict(
                    seed,
                    p=per,
                    e=e + ix[i] * per / bins,
                    width=d,
                    **summarize(bank[:, :, i : i + 1]),
                )
    return best


def search(k, a, masks, rho):
    t, span, ws, p, out = coarse(a, rho)
    known = [float(x["p"]) for x in masks]
    ans = []
    for j, sign in enumerate([1, -1]):
        used = []
        for i in np.argsort(-out[:, j, 0]):
            if match(p[i], known + used):
                continue
            z, h, ct = out[i, j]
            e = t + h * exposure
            e += round((t + span / 2 - e) / p[i]) * p[i]
            r = refine(
                a,
                span,
                dict(
                    kic=k,
                    rank=len(used) + 1,
                    sign=sign,
                    z=z,
                    ncycle=int(ct),
                    seed_e=e,
                    seed_p=p[i],
                    seed_width=ws[i],
                    trials=len(p),
                ),
            )
            used.append(p[i])
            ans.append(r)
            if len(used) >= 4:
                break
    return ans


def controls():
    m = stars()
    pool = manifests()
    stars_seen = set()
    for d, k, c in sorted(
        [
            (float(r["depth"]), k, r)
            for k in pool
            if len(pool[k]) >= 12
            for r in m[k]
            if 2.5 < float(r["p"]) < 46
            and r["name"].startswith("Kepler")
            and float(r["rho"]) > 0
        ],
        key=lambda v: (v[0], v[1], v[2]["name"]),
    ):
        if k in stars_seen:
            continue
        stars_seen.add(k)
        yield k, c, pool[k], [v for v in m[k] if v != c]
        if len(stars_seen) == 18:
            break


def control():
    allrows = []
    for i, (k, c, files, m) in enumerate(controls()):
        start = time.monotonic()
        train = series([v for j, v in enumerate(files) if j % 3 != 1], m)
        pred = search(k, train, m, float(c["rho"]))
        p = float(c["p"])
        e = float(c["t"])
        for r in pred:
            ok = (
                abs(r["p"] / p - 1) < 0.0008
                and abs((r["e"] - e + p / 2) % p - p / 2) < float(c["dur"]) / 24
                and r["sign"] == 1
            )
            allrows.append(
                dict(**r, name=c["name"], truth=p, ppm=c["depth"], hit=int(ok))
            )
        print(
            i,
            k,
            c["name"],
            np.round([p, pred[0]["p"], pred[0]["stat"]], 4),
            [v["rank"] for v in allrows if v["hit"] and v["kic"] == k],
            round(time.monotonic() - start, 2),
            flush=True,
        )
    write("raycontrols.csv", allrows)


def main(group, watch):
    targets = [r for r in source("dawnplan.csv") if int(r["group"]) == group]
    masks = source("dawnmasks.csv")
    assert targets
    stem = f"dawn{group:02}_"
    path = Path(f"ray{group:02}_search")
    path.mkdir(exist_ok=True)
    while True:
        index, train = [source(stem + k + ".csv") for k in ["index", "train"]]
        assert all(r["sample"] == "train" for r in train)
        results = []
        waiting = []
        for i, target in enumerate(targets):
            k = target["kic"]
            files = [r for r in index if r["kic"] == k]
            if files and len(files) < 9:
                continue
            ready = [r for r in train if r["kic"] == k]
            if not files or {r["name"] for r in files if r["sample"] == "train"} != {
                r["name"] for r in ready
            }:
                waiting.append(k)
                continue
            out = path / (k + ".csv")
            if not out.exists():
                known = [r for r in masks if r["kic"] == k]
                a = series(ready, known)
                pred = search(k, a, known, float(target["rho"]))
                write(out, pred)
                print(
                    i,
                    k,
                    round(max(v["stat"] for v in pred), 2),
                    round(pred[0]["p"], 6),
                    flush=True,
                )
            results.extend(read(out))
        if not waiting:
            assert len({r["kic"] for r in results}) * 8 == len(results)
            write(f"ray{group:02}_pred.csv", results)
            print("complete", group, len(results), flush=True)
            break
        if not watch:
            raise RuntimeError(waiting)
        time.sleep(40)


if __name__ == "__main__":
    if sys.argv[1] == "fetch":
        from sunrise import fetch, requests

        with requests.Session() as s:
            for k, c, files, m in controls():
                for r in files:
                    fetch(r, s)
    elif sys.argv[1] == "control":
        control()
    else:
        main(int(sys.argv[1]), "--watch" in sys.argv)
