"""Leave one complete eclipse out when predicting the light of the nearby binary."""

from scipy.ndimage import gaussian_filter1d
from scipy.stats import median_abs_deviation as mad
from emberbridge import np, Path, read, write, retrieve, base
from emberrun import selected
from emberscan import refine
from emberinject import put
import sys


def clock(t, y):
    # Starting points from the 20s scan, approximate only. Separate odd and even timing offsets.
    p, e = 1.1722, 4219.485
    a = []
    for n in range(int(np.floor((t[0] - e) / p)), int(np.ceil((t[-1] - e) / p)) + 1):
        mid = e + n * p
        x = (t - mid) * 1440
        ok = abs(x) < 21.0
        if ok.sum() < 100 or min(sum((x > 0) & ok), sum((x < 0) & ok)) < 45:
            continue
        coef = np.polyfit(x[ok], y[ok, 0], 4)
        z = np.arange(-3.0, 3.001, 0.002)
        b = np.polyval(coef, z)
        m = np.argmin(b)
        assert 0 < m < len(z) - 1
        a.append([n, mid + z[m] / 1440, b[m], sum(ok)])
    ns, ts, depth, count = np.array(a).T
    A = np.column_stack([np.ones(len(ns)), ns, ns % 2])
    q = np.linalg.lstsq(A, ts, rcond=None)[0]
    model = A @ q
    records = [
        dict(
            cycle=int(n),
            epoch=d,
            predicted=v,
            seconds=86400 * (d - v),
            sap_min=z,
            npoints=int(c),
        )
        for (n, d, z, c), v in zip(a, model)
    ]
    return q, records


def subtract(t, y, q):
    # Predict eclipse profiles from other cycles of the same parity only.
    e, p, off = q
    n = np.rint((t - e) / p).astype(int)
    x = (t - e - n * p - (n % 2) * off) * 4320
    u = abs(x) < 420
    k = np.rint(x[u]).astype(int) + 421
    model = np.zeros_like(y)
    group = n[u]
    # Profile per cycle. Align at fixed measured mean times, interpolate
    # at actual sample centers, taper adjustments away from eclipse.
    for m in (0, 1):
        cycles = np.unique(n[n % 2 == m])
        grid = np.full((len(cycles), 843, 2), np.nan)
        g = np.arange(-421, 422)
        for i, c in enumerate(cycles):
            hit = (n == c) & u
            if hit.sum() < 3:
                continue
            grid[i, k[group == c]] = y[hit]
            grid[i] -= (
                np.nanmedian(y[hit & (abs(x) > 285)], axis=0)
                if (hit & (abs(x) > 285)).sum() > 30
                else np.median(y, axis=0)
            )
        for i, c in enumerate(cycles):
            other = np.delete(grid, i, axis=0)
            assert np.min(np.isfinite(other[:, 12:-12, 0]).sum(0)) >= 3
            med = np.zeros((843, 2))
            med[12:-12] = np.nanmedian(other[:, 12:-12], axis=0)
            med = gaussian_filter1d(med, 3.0, axis=0)
            hit = (n == c) & u
            if not hit.any():
                continue
            prof = np.column_stack([np.interp(x[hit], g, med[:, j]) for j in range(2)])
            model[hit] = prof * np.clip((370 - abs(x[hit]))[:, None] / 75.0, 0.0, 1.0)
    return y - model


def get():
    v = read(base / "full404.csv")[0]
    t, y, m, sha = retrieve(v["file"])
    assert v["sha"] == sha
    return t, y, m


def run():
    t, y, m = get()
    q, records = clock(t, y)
    write("eclipse404.csv", records)
    print("binary period and reference", 2 * q[1], q[0], q[2] * 86400, len(records))
    for side in [0, 1]:
        print(
            side, np.median([a["sap_min"] for a in records if a["cycle"] % 2 == side])
        )
    rem = subtract(t, y, q)
    print("scatter", mad(y, axis=0, scale="normal"), mad(rem, axis=0, scale="normal"))
    rows = refine(t, rem)
    write("residual404.csv", rows)
    print(
        "best",
        [(round(v["period"], 5), round(v["score"], 2)) for v in rows if v["rank"] == 1],
        sum(selected(v) for v in rows),
    )
    if "--inject" in sys.argv:
        out = []
        for i, p in enumerate([0.3957, 0.72419, 1.54233, 3.1792]):
            for radius in [0.45, 0.92]:
                # Keep the true WD brightness on the corrected channel despite
                # the enormous negative excursions in the pipeline flux.
                e = 4219.49 + [0.001, 0.042, 0.143, 0.21][i]
                z = y.copy()
                z[:, 1] += np.median(y[:, 0]) * m[0] / m[1] - np.median(y[:, 1])
                v, d, loss, used = put(t, z, m, radius, p, e, 0.35)
                fake = y + (v - z)
                q1, _ = clock(t, fake)
                for mode, a in [("before", fake), ("after", subtract(t, fake, q1))]:
                    trials = refine(t, a)
                    direct = [
                        r
                        for r in trials
                        if r["sign"] == 1
                        and abs(r["period"] - p) < d * p / np.ptp(t)
                        and abs((r["epoch"] - e + p / 2) % p - p / 2) < d * 0.6
                    ]
                    best = direct[0] if direct else {}
                    out.append(
                        dict(
                            period=p,
                            radius=radius,
                            epoch=e,
                            duration=d,
                            fraction=loss,
                            n=used,
                            mode=mode,
                            rank=best.get("rank", 0),
                            score=best.get("score", 0),
                            selected=int(bool(best) and selected(best)),
                            all_selected=sum(selected(r) for r in trials),
                        )
                    )
                    print(
                        i,
                        radius,
                        mode,
                        out[-1]["rank"],
                        round(out[-1]["score"], 2),
                        flush=True,
                    )
        write("inject404.csv", out)


if __name__ == "__main__":
    run()
