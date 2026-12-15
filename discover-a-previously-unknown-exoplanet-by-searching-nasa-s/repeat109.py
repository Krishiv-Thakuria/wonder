"""Rebuild each training prediction event by event with raw and corrected flux.
No reserved measurements are used. This diagnostic does not affect hold109.py.
"""

from scan109 import np, tick, clean, base, contrast, profile, read, write, Path
from compact109 import sector
import sys


def check(row, pred):
    blocks = [
        (sector(f), v) for f in row["train"].split() if (v := clean(row, f)) is not None
    ]
    t0 = np.floor(blocks[0][1][0][0]) - 1
    ts = np.arange(t0, blocks[-1][1][0][-1] + 1, tick)
    ids = np.zeros(len(ts), int)
    cache = {}
    for d in set(float(r["width"]) for r in pred):
        z = np.zeros((len(ts), 2))
        a = np.zeros_like(z)
        for s, (t, y) in blocks:
            i, j = np.searchsorted(ts, [t[0], t[-1]])
            ids[i:j] = s
            # Preserve arithmetic for corrected data and use the same grid for raw.
            z[i:j, 0] = profile(t, y[:, :1], ts[i:j], d).ravel()
            z[i:j, 1] = profile(t, y[:, 1:], ts[i:j], d).ravel()
            a[i:j] = contrast(t, y, ts[i:j], d)[0]
        cache[d] = z, a
    details, summary = [], []
    for r in pred:
        sign = int(r["sign"])
        p, e, d = [float(r[k]) for k in ["period", "epoch", "width"]]
        z, a = cache[d]
        j = round((e - t0) / tick) + np.floor(
            np.arange(1 + int(len(ts) * tick / p)) * (p / tick) + 0.5
        ).astype(int)
        j = j[j < len(ts)]
        j = j[z[j, 0] != 0]
        n = len(j)
        assert n == int(r["events"]), (row["tic"], r, n)
        sec = ids[j]
        y = z[j] * sign
        score = y.sum(axis=0) / np.sqrt(n)
        assert abs(score[0] - float(r["train_score"])) < 2e-5
        unique = np.unique(sec)
        omit = [
            y[sec != s].sum(axis=0) / np.sqrt(max(1, (sec != s).sum())) for s in unique
        ]
        summary.append(
            dict(
                **r,
                sectors=len(unique),
                raw_score=round(score[1], 6),
                weakest_omit=round(np.min(omit), 6),
                both_positive=(np.min(y, axis=1) > 0).sum(),
                median_corrected=round(sign * np.median(a[j, 0]), 3),
                median_raw=round(sign * np.median(a[j, 1]), 3),
            )
        )
        for i in j:
            details.append(
                dict(
                    tic=row["tic"],
                    sign=sign,
                    rank=r["rank"],
                    sector=ids[i],
                    btjd=round(ts[i], 7),
                    corr_ppm=round(a[i, 0], 2),
                    raw_ppm=round(a[i, 1], 2),
                    corr_z=round(z[i, 0], 5),
                    raw_z=round(z[i, 1], 5),
                )
            )
    return summary, details


def main():
    cache = Path("training_check")
    cache.mkdir(exist_ok=True)
    stats, events = [], []
    for r in read(base / "sample109.csv"):
        k = r["tic"]
        a, b = cache / (k + ".csv"), cache / (k + "-events.csv")
        file = Path("screen109", k + ".csv")
        if not file.exists() and "--partial" in sys.argv:
            continue
        pred = read(file)
        assert len(pred) == 12
        if not a.exists() or not b.exists():
            summary, details = check(r, pred)
            write(b, details)
            write(a, summary)
            print(k, summary[0]["raw_score"], summary[0]["weakest_omit"], flush=True)
        stored = read(a)
        assert [{c: v[c] for c in pred[0]} for v in stored] == pred
        stats.extend(stored)
        events.extend(read(b))
    write("paired109.csv", stats)
    write("training_events109.csv", events)
    print("predictions", len(stats), "windows", len(events))


if __name__ == "__main__":
    main()
