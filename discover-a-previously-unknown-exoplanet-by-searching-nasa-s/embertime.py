"""Refine saturated search scores using flux-weighted midpoints of well-measured events."""

import sys
import time

from scipy.ndimage import median_filter
from scipy.stats import median_abs_deviation as mad

from emberinject import Path, base, np, put, read, refine, retrieve, write


def recentre(t, y, r):
    per, epoch, d = [float(r[k]) for k in ["period", "epoch", "duration"]]
    sign = int(r["sign"])
    a = max(125.0, d * 86400)
    scatter = mad(np.diff(y, axis=0), axis=0, scale="normal") / np.sqrt(2.0)
    records = []
    for j in np.unique(np.rint((t - epoch) / per)):
        approx = epoch + j * per
        lo, hi = np.searchsorted(t, [approx - 6 * a / 86400, approx + 6 * a / 86400])
        x = (t[lo:hi] - approx) * 86400
        v = y[lo:hi]
        before = x < -3 * a
        after = x > 3 * a
        if min(sum(before), sum(after), sum(abs(x) < a)) < 4:
            continue
        m = np.median(v[before], axis=0)
        slope = (np.median(v[after], axis=0) - m) / (
            np.median(x[after]) - np.median(x[before])
        )
        drop = sign * (m + (x - np.median(x[before]))[:, None] * slope - v) / scatter
        z = np.min(drop, axis=1)
        peak = median_filter(z, size=3, mode="nearest")
        peak[abs(x) > 2 * a] = -100
        k = np.argmax(peak)
        if peak[k] < 4.5:
            continue
        # Require a connected dim interval and ordinary sample spacing.
        l = h = k
        while l > 0 and z[l - 1] > 1.75 and x[l] - x[l - 1] < 26:
            l -= 1
        while h + 1 < len(x) and z[h + 1] > 1.75 and x[h + 1] - x[h] < 26:
            h += 1
        if h - l < 1 or max(abs(x[l]), abs(x[h])) > 3 * a or l == 0 or h + 1 == len(x):
            continue
        if x[l] - x[l - 1] > 26 or x[h + 1] - x[h] > 26:
            continue
        w = drop[l : h + 1].mean(1).clip(0)
        if not np.sum(w):
            continue
        center = np.average(x[l : h + 1], weights=w)
        records.append((j, center))
    if len(records) < max(4, int(np.ceil(0.55 * int(r["n"])))):
        return None
    n, x = np.asarray(records).T
    A = np.column_stack([np.ones(len(n)), n])
    keep = np.ones(len(n), bool)
    for _ in range(3):
        step = np.linalg.lstsq(A[keep], x[keep], rcond=None)[0]
        diff = x - A @ step
        keep = abs(diff) < max(15.0, 3 * mad(diff, scale="normal"))
    if sum(keep) < max(4, int(np.ceil(0.55 * int(r["n"])))) or np.ptp(
        n[keep]
    ) * per < 0.45 * np.ptp(t):
        return None
    step = np.linalg.lstsq(A[keep], x[keep], rcond=None)[0]
    rms = np.sqrt(np.mean(((x - A @ step)[keep]) ** 2))
    if (
        rms > max(10.0, 0.12 * a)
        or abs(step[0]) > 1.5 * a
        or abs(step[1]) * np.ptp(t) / per > 4 * a
    ):
        return None
    return dict(
        period=per + step[1] / 86400,
        epoch=epoch + step[0] / 86400,
        centers=int(sum(keep)),
        scatter=rms,
    )


def simulate(n, start=0, watch=False):
    rows = read(
        "emberplan.csv" if Path("emberplan.csv").exists() else base / "emberplan.csv"
    )[:n]
    results = []
    for j, v in enumerate(rows):
        if j < start:
            continue
        file = v["search"]
        if watch:
            while not Path("embercache", file + ".npz").exists():
                time.sleep(12)
        t, y, meta, sha = retrieve(file)
        for q, r in enumerate([0.12, 0.27, 0.93]):
            trial = j * 3 + q
            rng = np.random.default_rng(2912207 + trial)
            p = [0.414, 1.395, 3.157][(j + q) % 3] * rng.uniform(0.945, 1.055)
            e = np.median(t) + p * rng.uniform(-0.5, 0.5)
            b = [0.31, 0.76, 0.94][(j + 2 * q) % 3]
            fake, dur, loss, nobs = put(t, y, meta, r, p, e, b)
            top = refine(t, fake)[0]
            adj = recentre(t, fake, top)
            f = adj if adj else top
            bound = 0.6 * top["duration"] * top["period"] / np.ptp(t) * 86400
            before = (top["period"] - p) * 86400
            after = (f["period"] - p) * 86400
            phase = abs((f["epoch"] - e + p / 2) % p - p / 2) * 86400
            results.append(
                dict(
                    trial=trial,
                    tic=v["tic"],
                    file=file,
                    sha=sha,
                    radius=r,
                    p=p,
                    original=top["period"],
                    duration=top["duration"],
                    train=top["score"],
                    width_min=dur * 1440,
                    centers=f.get("centers", 0),
                    scatter=f.get("scatter", -1),
                    before_s=before,
                    after_s=after,
                    bound_s=bound,
                    epoch_offset_s=phase,
                    within=int(abs(after) <= bound and phase < dur * 43200),
                )
            )
            print(
                trial,
                v["tic"],
                round(before, 3),
                round(after, 3),
                round(bound, 3),
                results[-1]["centers"],
                results[-1]["within"],
                flush=True,
            )
            write("embertime.csv" if start == 0 else "embertime_check.csv", results)


if __name__ == "__main__":
    simulate(
        int(sys.argv[1]),
        int(sys.argv[2]) if len(sys.argv) > 2 else 0,
        "--watch" in sys.argv,
    )
