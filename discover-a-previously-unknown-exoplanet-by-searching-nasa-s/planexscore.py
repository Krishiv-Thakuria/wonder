"""Finite-exposure, separate-date check at exactly the frozen phase."""

import csv
import gzip

from planeextra import base, np, read, write

draws = 4096


def depth(t, y, P, E, D, shift):
    dt = np.median(np.diff(t))
    epochs = np.arange(np.floor((min(t) - E) / P) - 1, np.ceil((max(t) - E) / P) + 1)
    centers = E + P * (epochs[None, :] + shift[:, None])
    mid = centers.ravel()
    window = max(2.8 * D, 5 * dt)
    nn = int(np.ceil(window / dt)) + 3
    results = np.full((len(mid), 2), np.nan)
    for start in range(0, len(mid), 3000):
        z = mid[start : start + 3000]
        idx = np.searchsorted(t, z)[:, None] + np.arange(-nn, nn)[None, :]
        idx = np.clip(idx, 0, len(t) - 1)
        xx = (t[idx] - z[:, None]) / D
        selected = (np.abs(xx) < window / D) & np.column_stack(
            [np.ones(len(idx), bool), np.diff(idx, axis=1) > 0]
        )
        # Fraction of the assumed integration time inside the proposed transit.
        h = np.clip((0.5 + dt / (2 * D) - np.abs(xx)) * D / dt, 0, min(1, D / dt))
        A = np.stack([np.ones_like(xx), xx, -h], axis=2)
        A[~selected] = 0
        good = (
            (np.sum((xx < -0.75) & selected, axis=1) >= 3)
            & (np.sum((xx > 0.75) & selected, axis=1) >= 3)
            & (np.sum(h * selected, axis=1) >= 0.45 * D / dt)
        )
        if not np.any(good):
            continue
        a = A[good]
        bet = np.linalg.solve(
            a.transpose(0, 2, 1) @ a, a.transpose(0, 2, 1) @ y[idx[good]]
        )
        results[start : start + len(z)][good] = bet[:, 2, :]
    return epochs, results.reshape(len(shift), len(epochs), 2)


def measure(x):
    n = np.sum(np.isfinite(x[:, :, 0]), axis=1)
    num = np.nansum(x, axis=1)
    mean = num / np.maximum(n[:, None], 1)
    ss = np.nansum((x - mean[:, None, :]) ** 2, axis=1)
    se = np.sqrt(ss / np.maximum(n[:, None] * (n[:, None] - 1), 1))
    high = np.max(np.where(np.isfinite(x), x, -np.inf), axis=1)
    stat = (num - high) / (np.maximum(n[:, None] - 1, 1) * np.maximum(se, 1.0e-9))
    stat[n < 5] = -1e6
    return n, mean, se, stat.min(axis=1)


def run():
    with gzip.open("planexdata.csv.gz", "rt") as f:
        data = list(csv.DictReader(f))
    output = []
    events = []
    for k in dict.fromkeys(v["tic"] for v in read(base / "planeextra.csv")):
        sectors = sorted({int(r["sector"]) for r in data if r["tic"] == k})
        if not sectors:
            print(k, "no data")
            continue
        r = next(v for v in read(base / "planeextra.csv") if v["tic"] == k)
        p, e, d = [float(r[f]) for f in ["period", "epoch", "width"]]
        profiles = []
        for s in sectors:
            a = np.array(
                [
                    [float(v[f]) for f in ("t", "corr", "raw")]
                    for v in data
                    if v["tic"] == k and int(v["sector"]) == s
                ]
            )
            offsets = np.r_[0.0, np.random.default_rng(78900 + s).uniform(size=draws)]
            epochs, v = depth(a[:, 0], a[:, 1:], p, e, d, offsets)
            profiles.append(v)
            for epoch, (b, c) in zip(epochs, v[0]):
                if np.isfinite(b):
                    events.append(
                        dict(tic=k, sector=s, epoch=int(epoch), corr=b, raw=c)
                    )
        x = np.concatenate(profiles, axis=1)
        n, mean, se, stat = measure(x)
        ge = sum(stat[1:] >= stat[0])
        positive = [v for v in events if v["tic"] == k and min(v["raw"], v["corr"]) > 0]
        count = len({v["sector"] for v in positive})
        passed = (
            n[0] >= 5
            and len(positive) >= 4
            and count >= 2
            and stat[0] >= 3
            and 3 * (1 + ge) / (1 + draws) <= 0.05
        )
        output.append(
            dict(
                tic=k,
                toi=r["toi"],
                period=p,
                sectors=len(sectors),
                n=n[0],
                positive=len(positive),
                positive_sectors=count,
                corr=mean[0, 0],
                corr_err=se[0, 0],
                raw=mean[0, 1],
                raw_err=se[0, 1],
                score=stat[0],
                ge=ge,
                passed=int(passed),
            )
        )
        print(
            k,
            len(sectors),
            n[0],
            len(positive),
            mean[0].round(),
            se[0].round(),
            round(stat[0], 3),
            ge,
            passed,
            flush=True,
        )
    if events:
        write("planexevents.csv", events)
    if output:
        write("planexresult.csv", output)


def test():
    for dt in (1 / 48, 1 / 144, 1 / 432):
        d = 0.038
        t = dt * (np.arange(0, int(23 / dt)) + 0.37)
        p = 2.8834
        n = np.round((t - 1) / p)
        dx = t - 1 - p * n
        integral = (
            np.maximum(
                0, np.minimum(dx + dt / 2, d / 2) - np.maximum(dx - dt / 2, -d / 2)
            )
            / dt
        )
        y = 2 + 20 * t - integral * 347.5
        ep, x = depth(t, np.column_stack([y, -y]), p, 1.0, d, np.array([0.0]))
        z = x[0][np.isfinite(x[0, :, 0])]
        assert len(z) >= 7
        np.testing.assert_allclose(z, np.tile([347.5, -347.5], (len(z), 1)), atol=1e-7)
        print(round(dt * 1440, 1), len(z), "windows")


if __name__ == "__main__":
    import sys

    if "--test" in sys.argv:
        test()
    else:
        run()
