"""Compare actual crossings to other binary orbits at matching stellar phases."""

import subprocess, time
from pathlib import Path as Path
from cbflux import np, fold, start, dt, length, path, leg, read as read
from cbcontrol import one
from cbscan import write as write

widths = (0.14, 0.22, 0.34)
speeds = (0.30, 0.3875, 0.4625, 0.575, 0.70, 0.825)


def raw(v, part, add=None):
    out = []
    b, e = float(v["p"]), float(v["t0"])
    for q in range(18):
        f = path(v["kic"], q)
        if leg(q) != part or not f.exists():
            continue
        with np.load(f) as a:
            t, y = a["t"], a["y"].T.astype(float)
        phase = fold(t, e, b)
        ok = (abs(phase) > 0.90 * float(v["pwidth"]) + 0.032 / b) & (
            abs(fold(phase, float(v["sep"]), 1)) > 0.90 * float(v["swidth"]) + 0.032 / b
        )
        if sum(ok) < 200:
            continue
        t = t[ok]
        z = 1.0e6 * (y[ok] / np.median(y[ok], axis=0) - 1)
        theta = phase[ok] * 2 * np.pi
        if add:
            p, epoch, d, u, depth = add
            loc = t + u * b / (2 * np.pi) * np.sin(theta)
            z -= (
                depth
                * np.clip((0.5 - abs(fold(loc, epoch, p)) * p / d) / 0.18, 0, 1)[
                    :, None
                ]
            )
        out.append((q, t, np.sin(theta) * b / (2 * np.pi), np.cos(theta), z))
    return out


def project(s, u, ds=widths):
    payload = []
    later = []
    for q, t, sine, cosine, y in s:
        x = t + u * sine
        a = np.column_stack((t, x, 1 + u * cosine, y))
        assert min(np.diff(x)) > 0 and min(a[:, 2]) > 0
        pix = np.arange(
            max(0, int(np.ceil((x[0] - start) / dt))),
            min(length, int(np.floor((x[-1] - start) / dt)) + 1),
        )
        times = start + dt * pix
        if len(pix) == 0:
            continue
        payload.append(
            f"{len(t)} {len(ds)} {len(times)}|".encode()
            + a.tobytes()
            + np.asarray(ds, "f8").tobytes()
            + times.tobytes()
        )
        later.append((q, pix))
    h = subprocess.check_output(["./cbshape"], input=b"".join(payload))
    buf = np.frombuffer(h, "f8").reshape(-1, 4)
    i = 0
    for q, pix in later:
        n = len(pix) * len(ds)
        yield q, pix, buf[i : i + n].reshape(len(ds), len(pix), 4)
        i += n
    assert i == len(buf)


def adjust(x, b, subtract=True):
    loc = np.flatnonzero(x[:, 2])
    if len(loc) < 70:
        return
    val = x[loc, :2].astype(float)
    if subtract:
        # Bin by projected phase at the nearest grid interval, with the
        # actual noninteger binary period retained in the phase calculation.
        n = round(b / dt)
        code = np.floor((loc * dt / b % 1) * n + 0.5).astype(int) % n
        order = np.argsort(code)
        counts = np.bincount(code, minlength=n)
        dest = np.arange(len(loc)) - np.repeat(np.cumsum(counts) - counts, counts)
        a = np.full((n, counts.max(), 2), np.nan)
        a[code[order], dest] = val[order]
        live = counts >= 6
        center = np.zeros((n, 2))
        scale = np.ones((n, 2))
        center[live] = np.nanmedian(a[live], axis=1)
        scale[live] = np.maximum(
            1.0, 1.4826 * np.nanmedian(abs(a[live] - center[live, None]), axis=1)
        )
        val = (val - center[code]) / scale[code]
        x[loc[~live[code]]] = 0
    ok = x[loc, 2] > 0
    if sum(ok) < 60:
        x[:] = 0
        return
    val -= np.median(val[ok], axis=0)
    val /= np.maximum(0.50, 1.4826 * np.median(abs(val[ok]), axis=0))
    x[loc[ok], :2] = np.clip(val[ok], -4.5, 4.5)


def build(v, s, u, ds=widths, subtract=True):
    x = np.zeros((len(ds), length, 3), dtype="f4")
    for q, pix, table in project(s, u, ds):
        for j, y in enumerate(table):
            valid = y[:, 2] > 0
            if sum(valid) < 60:
                continue
            z = y[valid, :2] * np.sqrt(y[valid, 2:3])
            z -= np.median(z, axis=0)
            z /= np.maximum(1, 1.4826 * np.median(abs(z), axis=0))
            loc = pix[valid]
            assert not x[j, loc, 2].any()
            x[j, loc, :2] = np.clip(z, -20, 20)
            x[j, loc, 2] = q + 1
    for y in x:
        adjust(y, float(v["p"]), subtract)
    return x


def scan(v):
    b = float(v["p"])
    lo, hi = 3.6 * b, min(9.5 * b, 155.0)
    k = v["kic"]
    t0 = time.monotonic()
    s = raw(v, "train")
    if len(s) < 3 or hi <= lo:
        return []
    output = []
    for u in speeds:
        profiles = build(v, s, u)
        for d, x in zip(widths, profiles):
            for r in one(x, lo, hi, d, 6):
                output.append(
                    dict(
                        kic=k,
                        binary=b,
                        speed=u,
                        shift=u * b / (2 * np.pi),
                        width=d,
                        **r,
                    )
                )
    if output:
        top = max((r for r in output if r["sign"] == 1), key=lambda r: r["score"])
        print(
            k,
            len(output),
            round(time.monotonic() - t0, 1),
            *[
                round(top[f], 5)
                for f in ("period", "epoch", "speed", "width", "score", "positive", "n")
            ],
            flush=True,
        )
    return output
