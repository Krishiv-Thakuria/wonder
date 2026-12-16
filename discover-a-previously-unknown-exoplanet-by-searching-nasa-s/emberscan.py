"""Blind search for brief periodic white dwarf eclipses in a single TESS sector."""

import hashlib
import re
import subprocess
import time
from io import BytesIO
from pathlib import Path

import numpy as np
import requests
from astropy.io import fits
from scipy.stats import median_abs_deviation as mad

from measure import write

cache = Path("embercache")
control = "tess2024142205832-s0079-0000000267574918-0274-a_fast-lc.fits"
day = 4320.0
widths = [4, 7, 12, 20, 34, 55]  # numbers of twenty-second samples
steps = [2, 2, 3, 5, 8, 13]
base = Path(__file__).resolve().parent


def retrieve(name, save=True):
    assert re.fullmatch(
        "tess[0-9]+-s[0-9]{4}-[0-9]{16}-[0-9]{4}-[as]_fast-lc[.]fits", name
    )
    cache.mkdir(exist_ok=True)
    f = cache / (name + ".npz")
    if not f.exists():
        sec, k = name.split("-")[1:3]
        if Path(name).exists():
            binary = Path(name).read_bytes()
        else:
            path = "/".join(k[j : j + 4] for j in range(0, 16, 4))
            time.sleep(5)
            r = requests.get(
                f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{sec}/{path}/{name}",
                timeout=180,
            )
            r.raise_for_status()
            binary = r.content
            tag = r.headers.get("ETag", "").strip('"')
            if re.fullmatch("[a-f0-9]{32}", tag):
                assert hashlib.md5(binary).hexdigest() == tag
        assert binary.startswith(b"SIMPLE")
        with fits.open(BytesIO(binary)) as h:
            assert int(h[0].header["TICID"]) == int(k) and h[0].header["SECTOR"] == int(
                sec[1:]
            )
            assert abs(h[1].header["TIMEDEL"] * day - 1) < 0.0001
            a = h[1].data
            t = a["TIME"].astype(float)
            y = np.column_stack([a[n] for n in ["SAP_FLUX", "PDCSAP_FLUX"]])
            ok = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(y).all(1)
            t, y = t[ok], y[ok]
            assert len(t) > 4000 and np.all(np.diff(t) > 0)
            meta = [h[1].header.get(s, np.nan) for s in ["CROWDSAP", "FLFRCSAP"]]
        if not save:
            return (
                t,
                y.astype(float),
                np.array(meta, dtype=float),
                hashlib.sha256(binary).hexdigest(),
            )
        tmp = f.with_suffix(".tmp")
        with tmp.open("wb") as g:
            np.savez_compressed(
                g,
                t=t,
                y=y,
                meta=np.array(meta, dtype=float),
                sha=hashlib.sha256(binary).hexdigest(),
            )
        tmp.replace(f)
    with np.load(f) as data:
        return data["t"], data["y"].astype(float), data["meta"], str(data["sha"])


def profile(t, y, width):
    # Make a gap-aware matched filter at *every* 20 s sample time. Compare
    # equal intervals to either side, with their centers 1.3 widths away.
    n = int(np.ceil((t[-1] - t[0]) * day)) + 1
    idx = np.rint((t - t[0]) * day).astype(int)
    obs = np.zeros((n, 3))
    np.add.at(obs, idx, np.column_stack([np.ones(len(t)), y - np.median(y, axis=0)]))
    cum = np.vstack([np.zeros(3), obs.cumsum(0)])
    a = np.arange(n) - width // 2

    def window(offset):
        lo = a + offset
        m = cum[np.clip(lo + width, 0, n)] - cum[np.clip(lo, 0, n)]
        return m[:, 0], m[:, 1:] / np.maximum(m[:, :1], 1)

    dist = round(width * 1.3)
    left, l = window(-dist)
    count, c = window(0)
    right, r = window(dist)
    ok = np.minimum(np.minimum(left, right), count) >= width * 0.71
    dep = (l + r) / 2 - c
    dep -= np.median(dep[ok], axis=0)
    scale = mad(dep[ok], axis=0, scale="normal")
    if np.any(scale <= 0) or sum(ok) < 1600:
        raise ValueError("insufficient measurements")
    z = np.clip(dep / scale, -8.0, 8.0)
    z[~ok] = 0.0
    val = z.mean(1)
    val[ok & (val == 0)] = 1.0e-9
    return val, z, dep, ok


def coarse(t, y, make_profile=profile):
    span = (t[-1] - t[0]) * day
    out = []
    profiles = {}
    for d, step in zip(widths, steps):
        z, terms, delta, ok = make_profile(t, y, d)
        profiles[d] = (z, terms, delta, ok)
        a = z[::step].astype("f4")
        pmin = max(0.165 * day, 14 * d)
        pmax = min(8.0 * day, 9998.0 * step, span * 0.42)
        ps = np.exp(np.arange(np.log(pmin), np.log(pmax), 0.52 * d / span))
        g = np.column_stack([ps / step, np.zeros(len(ps))])
        head = np.array([len(a), 1, len(g), 3, int(np.ceil(g[-1, 0]))], dtype="i4")
        payload = head.tobytes() + a.tobytes() + g.tobytes()
        x = np.frombuffer(
            subprocess.check_output(["./phase109"], input=payload), dtype="f8"
        ).reshape(-1, 6)
        for sign, col in [(1, 0), (-1, 3)]:
            used = []
            for j in np.argsort(-x[:, col], kind="stable"):
                p = ps[j]
                if any(abs(p / g - 1.0) < max(0.0003, 2 * d / span) for g in used):
                    continue
                if x[j, col] < 0.01:
                    break
                e = x[j, col + 1] * step
                e += np.rint((span / 2 - e) / p) * p
                out.append((sign, d, p, e, x[j, col], len(g)))
                used.append(p)
                if len(used) >= 10:
                    break
    return out, profiles


def refine(t, y, make_profile=profile):
    peaks, bank = coarse(t, y, make_profile)
    span = (t[-1] - t[0]) * day
    out = []
    for sign, d, p, e, score, ntry in peaks:
        z, terms, dep, ok = bank[d]
        offsets, shifts = np.meshgrid(
            np.arange(-5, 6) * 0.08 * d, np.arange(-5, 6) * 0.08 * d
        )
        pp = p * (1 + shifts.ravel() / span)
        ee = e + offsets.ravel()
        cycle = np.arange(np.floor(-e / p) - 1, np.ceil((span - e) / p) + 2)
        idx = np.rint(ee[:, None] + pp[:, None] * cycle).astype(int)
        valid = (idx >= 0) & (idx < len(z))
        idx = idx.clip(0, len(z) - 1)
        valid &= ok[idx]
        n = valid.sum(1)
        hits = z[idx] * sign * valid
        total = hits.sum(1)
        raw = total / np.sqrt(np.maximum(n, 1))
        drop = (total - hits.max(1)) / np.sqrt(np.maximum(n - 1, 1))
        stat = np.where(n >= 3, np.minimum(raw, drop + 1.4), -1e6)
        j = np.argmax(stat)
        if stat[j] < -1.0e4:
            continue
        ids = idx[j, valid[j]]
        bycol = sign * terms[ids].sum(0) / np.sqrt(len(ids))
        loss = sign * dep[ids].mean(axis=0)
        out.append(
            dict(
                sign=sign,
                score=stat[j],
                all=raw[j],
                drop=drop[j],
                n=n[j],
                positive=sum(z[ids] * sign > 0),
                period=pp[j] / day,
                epoch=t[0] + (ee[j] + (0.0 if d % 2 else -0.5)) / day,
                duration=d / day,
                raw=bycol[0],
                corr=bycol[1],
                sap_loss=loss[0],
                pdc_loss=loss[1],
                coarse=score,
                ntry=ntry,
            )
        )
    best = []
    for sign in [1, -1]:
        unique = []
        for row in sorted(
            (r for r in out if r["sign"] == sign), key=lambda r: -r["score"]
        ):
            p = row["period"]
            if any(abs(p / q - 1) < 0.002 for q in unique):
                continue
            unique.append(p)
            best.append(dict(rank=len(unique), **row))
            if len(unique) == 8:
                break
    return best


if __name__ == "__main__":
    start = time.monotonic()
    t, y, meta, sha = retrieve(control)
    print("observations", len(t), meta, sha, flush=True)
    result = refine(t, y)
    write("embercontrol.csv", result)
    for r in result:
        if r["rank"] <= 4:
            print(
                r["sign"],
                r["rank"],
                r["n"],
                *[
                    round(float(r[k]), 7)
                    for k in ("period", "epoch", "duration", "score", "raw", "corr")
                ],
            )
    print("seconds", time.monotonic() - start)
