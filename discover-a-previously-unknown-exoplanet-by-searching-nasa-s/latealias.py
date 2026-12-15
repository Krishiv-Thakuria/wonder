"""Test uncertainty in how many orbits separate two observing eras."""

from lateprofile import read, write, fits, prepare, standardize, sector, Path, np
import subprocess


def strip(f, ds, add=None):
    t, y = prepare(f, add)
    # Four exposure gates per 8 minutes.
    start = int(np.ceil(t[0] * 720))
    times = np.arange(start, int(t[-1] * 720) + 1) / 720
    a = fits(t, y, times, ds)
    z = standardize(a)
    return (sector(f), times, z, a)


def makebank(v, forecasts, era="hold", add=None):
    ds = np.unique([float(r["d"]) for r in forecasts])
    pieces = [strip(f, ds, add) for f in v[era].split()]
    return ds, pieces


def angles(clock, store):
    ds, pieces = store
    p, e, d, span = [float(clock[k]) for k in ["new_p", "new_e", "d", "span"]]
    j = int(np.where(ds == d)[0][0])
    sign = int(clock["sign"])
    n = int(np.ceil(720 * p))
    m = len(pieces)
    out = np.zeros((m, n, 2))
    rows = []
    center_cycles = []
    for i, (s, t, z, a) in enumerate(pieces):
        mid = (t[0] + t[-1]) / 2
        kc = int(np.rint((mid - e) / p))
        center_cycles.append(kc)
        # All indices are relative to the mid-time of this sector. Adjacent
        # phase bins differ by at most one measured two-minute exposure.
        cycles = np.arange(
            int(np.floor((t[0] - e) / p)) - 1, int(np.ceil((t[-1] - e) / p)) + 1
        )
        phase = np.arange(n) / n
        ids = np.rint(
            ((e - t[0]) + p * (cycles[:, None] + phase[None, :])) * 720
        ).astype(int)
        valid = (ids >= 0) & (ids < len(t))
        ids = np.clip(ids, 0, len(t) - 1)
        valid &= a[j, ids, 4] > 0
        w = z[j].astype(float) * sign
        series = 0.75 * w[:, :2].mean(axis=1) + 0.25 * w[:, 2:].mean(axis=1)
        out[i, :, 0] = np.sum(series[ids] * valid, axis=0)
        out[i, :, 1] = valid.sum(axis=0)
        rows.append((s, cycles, ids, valid))
    cycle = np.array(center_cycles)
    half = 0.30 * d * p / span
    q = max(1, int(np.ceil(half * max(abs(cycle)) / (0.20 * d))))
    dp = np.linspace(-half, half, 2 * q + 1)
    delta = np.rint(dp[:, None] * cycle[None, :] * n / p).astype(int) % n
    return out, dp, delta, rows


def nulls(a, delta, u):
    m, n, _ = a.shape
    head = np.array([m, n, len(u), len(delta)], dtype="i4")
    phase = np.floor(u * n).astype("i4")
    body = (
        head.tobytes()
        + np.asarray(a, "f8").tobytes()
        + phase.tobytes()
        + delta.astype("i4").tobytes()
    )
    vals = subprocess.check_output(["./latealias"], input=body)
    return np.frombuffer(vals, dtype="f8").reshape(-1, 2)


def python_check(a, delta, u):
    m, n, _ = a.shape
    phase = np.floor(u * n).astype("i4")
    ids = (delta[None, :, :] + phase[:, None, :]) % n
    z = a[np.arange(m), ids]
    s, count = z.sum(axis=2).transpose(2, 0, 1)
    valid = (count >= 6) & (np.sum(z[:, :, :, 1] > 0, axis=2) >= 2)
    drop = (s[:, :, None] - z[:, :, :, 0]) / np.sqrt(
        np.maximum(1, count[:, :, None] - z[:, :, :, 1])
    )
    value = np.minimum(s / np.sqrt(np.maximum(1, count)), drop.min(axis=2) + 1.6)
    return np.where(valid, value, -1e6).max(axis=1)


def resolve(clock, store, u, check=False):
    ds, pieces = store
    a, dp, delta, rows = angles(clock, store)
    scores = nulls(a, delta, u)
    if check:
        np.testing.assert_allclose(
            python_check(a, delta, u[:50]), scores[:50, 0], atol=1e-6
        )
    k = int(scores[0, 1])
    result = dict(
        tic=clock["tic"],
        sign=int(clock["sign"]),
        rank=int(clock["rank"]),
        period=float(clock["new_p"]),
        epoch=float(clock["new_e"]),
        width=float(clock["d"]),
        training=float(clock["value"]),
        trainweak=float(clock["weak"]),
        traindrop=float(clock["drop"]),
        options=len(dp),
        chosen=k,
        stat=scores[0, 0],
        fixed=nulls(a, delta[len(dp) // 2 : len(dp) // 2 + 1], u[:1])[0, 0],
    )
    columns = ["pdc", "sap", "pdc_line", "sap_line"]
    events = []
    if k >= 0:
        j = int(np.where(ds == result["width"])[0][0])
        sign = result["sign"]
        p = result["period"] + dp[k]
        for i, ((s, cycles, ids, valid), (_, t, z, raw)) in enumerate(
            zip(rows, pieces)
        ):
            b = delta[k, i]
            for y in np.flatnonzero(valid[:, b]):
                h = ids[y, b]
                cycle = round((t[h] - result["epoch"]) / p)
                diff = 1440 * (t[h] - result["epoch"] - p * cycle)
                events.append(
                    dict(
                        tic=result["tic"],
                        sign=sign,
                        rank=result["rank"],
                        sector=s,
                        cycle=cycle,
                        time=t[h],
                        offset_minutes=diff,
                        **{col: sign * z[j, h, l] for l, col in enumerate(columns)},
                        depth=sign * raw[j, h, 0],
                        depth_sap=sign * raw[j, h, 1],
                    )
                )
    n = len(events)
    z = np.array([[float(v[c]) for c in columns] for v in events]).reshape(-1, 4)
    total = z.sum(axis=0) / np.sqrt(max(1, n))
    positive = [v for v in events if min(v["pdc"], v["sap"]) > 0]
    result.update(
        tested_period=result["period"] + dp[k] if k >= 0 else np.nan,
        windows=n,
        positive=len(positive),
        sectors=len({v["sector"] for v in events}),
        positive_sectors=len({v["sector"] for v in positive}),
        **dict(zip(columns, total)),
    )
    return result, events, scores[1:, 0]
