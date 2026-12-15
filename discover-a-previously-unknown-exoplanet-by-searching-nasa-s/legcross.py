"""Test HD 156668 velocity-only predictions against the five separate TESS sectors."""

from pathlib import Path

from scipy.ndimage import median_filter
from scipy.stats import median_abs_deviation

from beatlist import read, write
from planeshape import D, fits, load, norm, np, sector, tick

durations = D[5:9]
columns = ["pdc", "sap", "line_pdc", "line_sap"]


def streams(add=None):
    out = []
    for f in Path("files156.txt").read_text().splitlines():
        t, y = load(f)
        if add:
            p, e, d, depth = add
            u = abs((t - e + p / 2) % p - p / 2) / d
            y -= depth * np.clip((0.5 - u) / 0.18, 0, 1)[:, None]
        z = y - median_filter(y, size=(11, 1), mode="nearest")
        good = (abs(z) < 10 * median_abs_deviation(z, axis=0, scale="normal")).all(1)
        t, y = t[good], y[good]
        first = int(np.ceil(t[0] / tick))
        pix = np.arange(first, int(t[-1] / tick) + 1)
        vals = fits(t, y, pix * tick, durations)
        out.append(
            (
                sector(f),
                first,
                norm(vals).transpose(1, 0, 2).copy(),
                vals.transpose(1, 0, 2).copy(),
            )
        )
    return out


def forecasts():
    heads = [
        (float(r["period"]), float(r["bjd"]) - 2457000) for r in read("legtime.csv")
    ]
    bank = [(float(r["period"]), float(r["epoch"])) for r in read("legbank.csv")]
    return np.array(heads + bank)


def arrivals(left, n, p, e, delta):
    lo = left - 0.5
    entry = (lo - e) / p - delta
    k = np.ceil(entry)
    t = e + (k + delta) * p
    assert n < 2 * p.min()
    for j in range(2):
        predicted = t + p * j
        idx = np.floor(predicted + 0.5).astype(int) - left
        yield idx, (idx >= 0) & (idx < n)


def batch(table, fore, delta):
    p, e = fore.T / tick
    shape = (len(delta), len(p), len(durations))
    count = np.zeros(shape, int)
    nsect = np.zeros(shape, int)
    sums = np.zeros((*shape, 4))
    for j, (_, start, y, _) in enumerate(table):
        anyobs = np.zeros(shape, bool)
        for idx, valid in arrivals(start, len(y), p, e, delta[:, j : j + 1]):
            a, b = np.nonzero(valid)
            v = y[idx[a, b]]
            ok = (v[:, :, :2] != 0).any(2)
            count[a, b] += ok
            anyobs[a, b] |= ok
            sums[a, b] += v * ok[:, :, None]
        nsect += anyobs
    vals = sums / np.sqrt(np.maximum(1, count))[:, :, :, None]
    good = (count >= 3) & (nsect >= 2)
    power = np.stack(
        (
            np.minimum(vals[:, :, :, 0], vals[:, :, :, 1]),
            -np.maximum(vals[:, :, :, 0], vals[:, :, :, 1]),
        ),
        axis=-1,
    )
    return np.where(good[:, :, :, None], power, -np.inf), vals, count, nsect


def individual(table, fore):
    rows = []
    for i, (p, e) in enumerate(fore):
        for sec, start, y, f in table:
            for cycle in range(
                int(np.floor((start * tick - e) / p)),
                2 + int(np.ceil(((start + len(y)) * tick - e) / p)),
            ):
                t = e + cycle * p
                ix = int(np.floor(t / tick + 0.5)) - start
                if not 0 <= ix < len(y):
                    continue
                for b, d in enumerate(durations):
                    if not (y[ix, b, :2] != 0).any():
                        continue
                    rows.append(
                        dict(
                            id=i,
                            sector=sec,
                            cycle=cycle,
                            time=t,
                            center=(start + ix) * tick,
                            width=d,
                            **dict(zip(columns, y[ix, b].astype(float))),
                            **{"depth_" + c: z for c, z in zip(columns, f[ix, b, :4])},
                        )
                    )
    return rows


def report(table, fore, ref):
    power, v, n, q = batch(table, fore, np.zeros((1, len(table))))
    ids = {0, 1}
    for sign in (0, 1):
        i, b = np.unravel_index(np.argmax(power[0, :, :, sign]), power.shape[1:3])
        ids.add(int(i))
    pick = sorted(ids)
    rows = individual(table, fore[pick])
    for r in rows:
        r["id"] = pick[r["id"]]
    write("legwindows.csv", rows)
    out = []
    for i, (p, e) in enumerate(fore):
        for b, d in enumerate(durations):
            if not np.isfinite(power[0, i, b, 0]):
                continue
            for h, sign in enumerate([1, -1]):
                s = power[0, i, b, h]
                x = v[0, i, b] * sign
                m = np.searchsorted(ref, s - 1.0e-10)
                out.append(
                    dict(
                        id=i,
                        period=p,
                        epoch=e,
                        width=d,
                        sign=sign,
                        n=n[0, i, b],
                        sectors=q[0, i, b],
                        score=s,
                        ge=len(ref) - m,
                        **dict(zip(columns, x)),
                    )
                )
    for sign in [1, -1]:
        for head in [0, 1, None]:
            keep = [
                r
                for r in out
                if r["sign"] == sign and (head is None or r["id"] == head)
            ]
            if not keep:
                continue
            r = max(keep, key=lambda u: u["score"])
            print(
                sign, head, r["id"], r["n"], r["width"], round(r["score"], 3), r["ge"]
            )
    write("legoptical.csv", [r for r in out if r["id"] in pick])
    for i in pick:
        for b, d in enumerate(durations):
            z = [r for r in rows if r["id"] == i and r["width"] == d]
            assert len(z) == n[0, i, b]
            assert len(set(r["sector"] for r in z)) == q[0, i, b]
            if z:
                np.testing.assert_allclose(
                    [sum(r[c] for r in z) / np.sqrt(len(z)) for c in columns],
                    v[0, i, b],
                    atol=1.0e-8,
                )
    assert len(out) > 0
    print("rows", len(out), "unique clocks", len({r["id"] for r in out}))


def run():
    table = streams()
    fore = forecasts()
    phases = np.random.default_rng(156668).uniform(size=(4096, len(table)))
    ref = []
    for i in range(0, len(phases), 32):
        best = batch(table, fore, phases[i : i + 32])[0].max(axis=(1, 2, 3))
        ref.extend(best)
        if i % 512 == 0:
            print(i, flush=True)
    ref = np.sort(ref)
    assert np.isfinite(ref).all()
    write(
        "legoptmax.csv", [dict(rank=i + 1, maximum=v) for i, v in enumerate(ref[::-1])]
    )
    print("99th", np.percentile(ref, 99))
    report(table, fore, ref)


if __name__ == "__main__":
    run()
