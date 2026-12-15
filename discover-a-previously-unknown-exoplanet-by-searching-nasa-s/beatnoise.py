"""Stress test against added white noise applied identically in both flux products."""

from beatsweep import scan_one, profiles, np, read, write, Path
from beatverify import actual
import sys


def trial(v, planet, truth, rep):
    k = v["kic"]
    p0 = float(planet["koi_period"])
    w = float(planet["koi_duration"]) / 24
    sigma = float(planet["koi_depth"]) * np.sqrt(700 * w / (p0 * 0.020434)) / 10
    prof = profiles(k, "train", noise_ppm=sigma, realization=rep)
    best = scan_one(k, provided=prof)[0]
    fixed = best if best["mode"] == 0 else scan_one(k, offsets=(0.0,), provided=prof)[0]
    assert fixed["mode"] == 0 and fixed["score"] <= best["score"] + 1.0e-6
    b = next(x for x in read("beatphases.csv") if x["kic"] == k)
    out = []
    for method, r in [("fixed", fixed), ("adaptive", best)]:
        p, e, d, m = (r[x] for x in ("period", "epoch", "width", "mode"))
        t = np.array(truth)
        u = e + p * np.rint((t - e) / p)
        tfit = u - m * d * np.sin(
            (u - 800) * 2 * np.pi / float(b["cycle"]) + float(b["phase"])
        )
        hits = int(sum(abs(t - tfit) < (w + d) / 2))
        match = abs(p / p0 - 1) < 0.001
        out.append(
            dict(
                kic=k,
                hidden=v["hidden"],
                rep=rep,
                noise_ppm=sigma,
                method=method,
                mode=m,
                period=p,
                reference=p0,
                epoch=e,
                width=d,
                score=r["score"],
                n=len(t),
                hits=hits,
                period_ok=int(match),
                timing_ok=int(match and hits >= len(t) * 0.75) if len(t) else "",
            )
        )
    return out


def report(rows):
    for method in ["fixed", "adaptive"]:
        a = [v for v in rows if v["method"] == method]
        print(
            method,
            len(a),
            sum(int(r["period_ok"]) for r in a),
            "period",
            sum(int(r["timing_ok"]) for r in a if r["timing_ok"] != ""),
            "timing of",
            sum(r["timing_ok"] != "" for r in a),
        )
    for a, b in zip(rows[::2], rows[1::2], strict=True):
        assert (a["kic"], a["rep"]) == (b["kic"], b["rep"])
        if a["timing_ok"] != b["timing_ok"]:
            print(a["hidden"], a["rep"], a["timing_ok"], b["timing_ok"])


if __name__ == "__main__":
    if "--offline" in sys.argv:
        report(read("beatnoise.csv"))
    else:
        truth = actual()
        cat = {r["kepoi_name"]: r for r in read("koi.csv")}
        folder = Path("noise")
        folder.mkdir(exist_ok=True)
        rows = []
        for v in read("beatstars.csv"):
            if not v["hidden"]:
                continue
            k = v["kic"]
            if (
                not (Path("beatpool") / (k + ".csv")).exists()
                and "--partial" in sys.argv
            ):
                continue
            for rep in [1, 2]:
                f = folder / f"{k}-{rep}.csv"
                if not f.exists():
                    write(f, trial(v, cat[v["hidden"]], truth[v["hidden"]], rep))
                rows.extend(read(f))
            print(k, len(rows), flush=True)
        write("beatnoise.csv", rows)
        report(rows)
