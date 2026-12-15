"""Carry single-sector 20-second predictions across years with bounded period uncertainty."""

import csv
from pathlib import Path

from emberscan import base, control, day, np, profile, retrieve, write

checks = [
    "tess2021175071901-s0040-0000000267574918-0211-a_fast-lc.fits",
    "tess2021204101404-s0041-0000000267574918-0212-a_fast-lc.fits",
]


def read(f):
    with Path(f).open() as h:
        return list(csv.DictReader(h))


def bridge(r, t, y, baseline, bank=None):
    p, e, d = [float(r[k]) for k in ["period", "epoch", "duration"]]
    sign = int(r["sign"])
    width = round(d * day)
    if bank is None:
        bank = {}
    if width not in bank:
        bank[width] = profile(t, y, width)
    val, z, loss, ok = bank[width]
    cycles = np.arange(
        int(np.floor((t[0] - e) / p)) - 2, int(np.ceil((t[-1] - e) / p)) + 3
    )
    # Allow 0.60 widths of phase drift over the search sector and at most
    # 0.16 widths between adjacent predictions in the earlier sector.
    half = 0.60 * d * p / baseline
    m = max(1, int(np.ceil(half * max(abs(cycles)) / (0.16 * d))))
    pp = p + np.linspace(-half, half, 2 * m + 1)
    times = e + pp[:, None] * cycles
    idx = np.rint((times - t[0]) * day + (0.5 if width % 2 == 0 else 0.0)).astype(int)
    valid = (idx >= 0) & (idx < len(val))
    idx = idx.clip(0, len(val) - 1)
    valid &= ok[idx]
    n = valid.sum(1)
    samples = sign * val[idx] * valid
    total = samples.sum(1)
    uncapped = total / np.sqrt(np.maximum(n, 1))
    omit = (total - samples.max(1)) / np.sqrt(np.maximum(n - 1, 1))
    stat = np.minimum(uncapped, omit + 1.4)
    stat[n < 3] = -100.0
    q = np.argmax(stat)
    ids = idx[q, valid[q]]
    a = sign * z[ids]
    depth = sign * loss[ids]
    out = dict(
        rank=r["rank"],
        sign=sign,
        train=r["score"],
        train_n=r["n"],
        p=p,
        epoch=e,
        width=d,
        half_sec=half * 86400,
        trials=len(pp),
        nominal=stat[m],
        stat=stat[q],
        full=uncapped[q],
        drop=omit[q],
        n=len(ids),
        positive=sum(np.min(a, axis=1) > 0),
        raw=a[:, 0].sum() / np.sqrt(max(len(ids), 1)),
        corr=a[:, 1].sum() / np.sqrt(max(len(ids), 1)),
        earlier_p=pp[q],
        delta_sec=(pp[q] - p) * 86400,
    )
    trace = [
        dict(
            cycle=k,
            predicted_time=u,
            z_sap=s[0],
            z_corr=s[1],
            loss_sap=v[0],
            loss_corr=v[1],
        )
        for k, u, s, v in zip(cycles[valid[q]], times[q, valid[q]], a, depth)
    ]
    return out, trace


if __name__ == "__main__":
    f = Path("embercontrol.csv")
    top = read(f if f.exists() else base / f)
    train, _, _, _ = retrieve(control)
    allrows = []
    traces = []
    for filename in checks:
        t, y, meta, sha = retrieve(filename)
        bank = {}
        for r in top:
            a, v = bridge(r, t, y, np.ptp(train), bank)
            allrows.append(dict(file=filename, sha256=sha, **a))
            if int(r["rank"]) == 1 and int(r["sign"]) == 1:
                print(filename, a, flush=True)
                traces.extend(dict(file=filename, **x) for x in v)
    write("embercheck.csv", allrows)
    write("emberevents.csv", traces)
