"""Test the entire eclipse and brightening treatment with injected events in real flux."""

from eclipse404 import (
    get,
    clock,
    subtract,
    mad,
    put,
    np,
    write,
    read,
    base,
    refine,
    selected,
)
from scipy.ndimage import median_filter, uniform_filter1d
from emberbridge import retrieve
from emberscan import control
from glint2153 import measure


def mask(t, y):
    high = y - median_filter(y, (121, 1), mode="nearest")
    noise = mad(np.diff(y, axis=0), axis=0, scale="normal") / 2**0.5
    score = (high / noise).min(1)
    hot = (score > 6.5) | (uniform_filter1d(score, 7) > 3)
    flash = t[hot]
    return np.searchsorted(flash, t - 26 / 1440) == np.searchsorted(
        flash, t + 6 / 1440, side="right"
    )


def report(label, t, y):
    keep = mask(t, y)
    best = refine(t[keep], y[keep])
    print(
        label,
        sum(keep),
        len(keep),
        sum(selected(v) for v in best),
        round(best[0]["score"], 3),
        round(best[0]["period"], 6),
        flush=True,
    )
    return [
        dict(name=label, total=len(t), used=sum(keep), chosen=int(selected(v)), **v)
        for v in best
    ]


def run():
    t, y, m, sha = retrieve(control)
    table = report("WD1856", t, y)
    t, y, m, sha = retrieve(read(base / "glint2153_input.csv")[0]["file"])
    table += report("WD2153", t, y)
    t, y, m = get()
    q, _ = clock(t, y)
    clean = subtract(t, y, q)
    keep = mask(t, clean)
    table += report("TIC404156391", t, clean)
    write("coolscan.csv", table)
    details = []
    for r in read("residual404.csv"):
        if not selected(r):
            continue
        for v in measure("404", t, clean, r)[0]:
            u = abs(t - v["time"]) < 2 * float(r["duration"])
            good = keep[u].mean()
            details.append(dict(rank=r["rank"], p=r["period"], fraction_kept=good, **v))
    write("cool404_events.csv", details)
    results = []
    for trial in read("inject404.csv"):
        if trial["mode"] != "after":
            continue
        w, p, e = [float(trial[k]) for k in ("radius", "period", "epoch")]
        z = y.copy()
        z[:, 1] += np.median(y[:, 0]) * m[0] / m[1] - np.median(y[:, 1])
        v, d, loss, n = put(t, z, m, w, p, e, 0.35)
        fake = y + v - z
        q, _ = clock(t, fake)
        a = subtract(t, fake, q)
        keep = mask(t, a)
        step = refine(t[keep], a[keep])
        rows = [
            r
            for r in step
            if r["sign"] == 1
            and abs(r["period"] - p) < d * p / np.ptp(t)
            and abs((r["epoch"] - e + p / 2) % p - p / 2) < d * 0.6
        ]
        best = rows[0] if rows else {}
        results.append(
            dict(
                period=p,
                radius=w,
                epoch=e,
                all=n,
                retained=int(((v[:, 0] != z[:, 0]) & keep).sum()),
                nclean=sum(keep),
                rank=best.get("rank", 0),
                score=best.get("score", 0),
                selected=int(bool(best) and selected(best)),
                all_selected=sum(selected(r) for r in step),
            )
        )
        print(p, w, results[-1]["rank"], results[-1]["selected"], flush=True)
    write("cool404.csv", results)


if __name__ == "__main__":
    run()
