"""Standalone check of CM Dra. Uses only public FITS files, NumPy and Astropy."""

import csv, hashlib, sys, time
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from astropy.io import fits

P = 27.93320342473216
T = 2318.6929101769497
BINARY = 1.268390011
ECLIPSE = 1738.66065
# CM Dra two-minute light curves from the two published tests.
FILES = {
    56: (
        "tess2022244194134-s0056-0000000199574208-0243-s_lc.fits",
        "df2a6093e5b46aba4714c9b3916b26cd43e5fa42f8dc2a864d33532c12534e9e",
    ),
    76: (
        "tess2024058030222-s0076-0000000199574208-0271-s_lc.fits",
        "cae51ee03c2570ce85da8a813ea40b9e768c7d8701b6c513c7dd947fee9204f1",
    ),
    77: (
        "tess2024085201119-s0077-0000000199574208-0272-s_lc.fits",
        "38808caadd7c43698351d12f9236d7fef1b14d1812d941397c83a577706ae853",
    ),
    78: (
        "tess2024114025118-s0078-0000000199574208-0273-s_lc.fits",
        "d1c3c2fbeebffdf0ce56a1746f9e969035af073ded02d07f03aee75c4de7477a",
    ),
    79: (
        "tess2024142205832-s0079-0000000199574208-0274-s_lc.fits",
        "8a0ed78e3796bf756442454750fa2c4dd0bb2e7c6e2d7848de0ca0a757bd39c4",
    ),
    80: (
        "tess2024170053053-s0080-0000000199574208-0275-s_lc.fits",
        "a02c40cc1c97121c6a133ac02f1b8e2c2e60cf7b5272ba2424314f5147170f33",
    ),
    82: (
        "tess2024223182411-s0082-0000000199574208-0278-s_lc.fits",
        "ac90a90c9c7482f68540725f579566be4f25b0364d75bb7ae633f91c141e9192",
    ),
    83: (
        "tess2024249191853-s0083-0000000199574208-0280-s_lc.fits",
        "ab528b329d698522a6c2b5b944eed8c0b1d2e8439aa7208eb324f401783a07df",
    ),
    84: (
        "tess2024274222008-s0084-0000000199574208-0281-s_lc.fits",
        "3c40d9ab6c0ef93bc34d71a7d734f49520c14eb0a6d54f843585f3758cb053a1",
    ),
    85: (
        "tess2024300212641-s0085-0000000199574208-0282-s_lc.fits",
        "4a368dc905dcbc3b438eaf3540c31aa92871512b9b7955c3b99b9ceab2c7e226",
    ),
}


def fetch(s):
    name, sha = FILES[s]
    url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04}/0000/0001/9957/4208/{name}"
    path = Path(name)
    if not path.exists():
        time.sleep(3)
        with urlopen(url, timeout=120) as q:
            raw = q.read()
        assert hashlib.sha256(raw).hexdigest() == sha
        path.write_bytes(raw)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
    with fits.open(path, memmap=False) as data:
        assert data[0].header["SECTOR"] == s and data[0].header["TICID"] == 199574208
        a = data[1].data
        t, y = a["TIME"].astype(float), a["SAP_FLUX"].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(y)
        return t[ok], y[ok]


def windows(t, s):
    if s == 56:
        # Original physical aperture model, peaks and endpoints from cmforecast.csv.
        return [
            (2849.239747469083, 2849.270997469083),
            (2849.5953030246383, 2849.633497469083),
        ]
    # Original two-star rank-one reverse prediction at zero drift.
    spans = []
    scale = (P / BINARY) ** (2 / 3)
    for c in range(int((min(t) - T) / P) - 1, int((max(t) - T) / P) + 2):
        dt = np.arange(-1440, 1441) / 1440.0
        x = T + c * P + dt
        planet = scale * np.sin(2 * np.pi * dt / P)
        sine = np.sin(2 * np.pi * (x - ECLIPSE) / BINARY)
        for fraction in (0.2136 / 0.4443, -0.2307 / 0.4443):
            hit = np.flatnonzero(abs(planet - fraction * sine) < 0.210 / 3.7612)
            if not len(hit):
                continue
            for block in np.split(hit, 1 + np.flatnonzero(np.diff(hit) > 1)):
                spans.append((x[block[0]] - 0.5 / 1440, x[block[-1]] + 0.5 / 1440))
    return sorted([(a, b) for a, b in spans if max(t) >= a and min(t) <= b])


def sample(t, y, spans, cycle):
    # Compare medians with two equally weighted local reference bands,
    # separated from the transit by a 10-minute gap. Keep positive flares.
    v = t - cycle * BINARY
    ok = abs((t - ECLIPSE + BINARY / 4) % (BINARY / 2) - BINARY / 4) > 0.050
    rows = []
    for a, b in spans:
        q = ok & (v >= a) & (v <= b)
        before = ok & (v >= a - 65 / 1440) & (v <= a - 10 / 1440)
        after = ok & (v >= b + 10 / 1440) & (v <= b + 65 / 1440)
        if min(q.sum(), before.sum(), after.sum()) < 8:
            continue
        baseline = (np.median(y[before]) + np.median(y[after])) / 2
        loss = 1e6 * (1 - np.median(y[q]) / baseline)
        rows.append(
            dict(
                mid=(a + b) / 2 + cycle * BINARY,
                samples=q.sum(),
                before=before.sum(),
                after=after.sum(),
                ppm=loss,
            )
        )
    return rows


def run(only=False):
    out = []
    for s in FILES:
        if only and s != 56:
            continue
        t, y = fetch(s)
        spans = windows(t, s)
        sel = sample(t, y, spans, 0)
        ctrl = []
        for j in range(-28, 29):
            q = sample(t, y, spans, j)
            if len(q) == len(sel) == 2:
                ctrl.append(np.mean([u["ppm"] for u in q]))
        rank = (
            1 + sum(v > np.mean([r["ppm"] for r in sel]) for v in ctrl)
            if ctrl
            else None
        )
        print(
            "S",
            s,
            "drops (ppm)",
            [round(r["ppm"]) for r in sel],
            "pair rank",
            rank,
            "of",
            len(ctrl),
            flush=True,
        )
        for r in sel:
            out.append(dict(sector=s, **r, rank=rank, dates=len(ctrl)))
    print("Dimming", sum(r["ppm"] > 0 for r in out), "of", len(out))
    with open("cmquick56.csv" if only else "cmquick.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=out[0].keys())
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    run("--one" in sys.argv)
