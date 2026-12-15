"""Inject finite-exposure silhouettes into the newest 20s data of six bright targets."""

import sys
import time

from astropy.constants import GM_sun, R_earth, R_sun

from emberbridge import Path, base, day, np, read, retrieve, write
from emberrun import refine, selected
from model6257 import occult


def put(t, y, meta, radius, p, e, b):
    # Standardized test star, not a physical inference for the individual target.
    R = 0.012 * R_sun.value
    k = radius * R_earth.value / R
    a = (0.6 * GM_sun.value * (p * 86400 / (2 * np.pi)) ** 2) ** (1 / 3) / R
    dur = p / np.pi * np.arcsin(np.sqrt(((1 + k) ** 2 - b * b) / (a * a - b * b)))
    delta = (t - e + p / 2) % p - p / 2
    keep = abs(delta) < 0.5 * dur + 0.5 / day
    phi = (delta[keep, None] + np.arange(-5, 6)[None, :] / (11 * day)) * (2 * np.pi / p)
    z = np.sqrt(b * b + (a * a - b * b) * np.sin(phi) ** 2)
    loss = occult(z.ravel(), k, 0.3, 0.1).reshape(z.shape).mean(1)
    res = y.copy()
    res[keep] -= loss[:, None] * np.median(y, axis=0) * np.array([meta[0], 1.0])
    return res, dur, np.max(loss), sum(keep)


def run(watch):
    rows = read(
        "emberplan.csv" if Path("emberplan.csv").exists() else base / "emberplan.csv"
    )[:6]
    out = []
    for j, v in enumerate(rows):
        name = v["search"]
        if watch:
            while not Path("embercache", name + ".npz").exists():
                time.sleep(12)
        t, y, meta, sha = retrieve(name)
        assert np.all(np.isfinite(meta)) and 0 < meta[0] <= 1
        for q, r in enumerate([0.12, 0.27, 0.93]):
            trial = j * 3 + q
            rng = np.random.default_rng(2912207 + trial)
            p = [0.414, 1.395, 3.157][(j + q) % 3] * rng.uniform(0.945, 1.055)
            e = np.median(t) + p * rng.uniform(-0.5, 0.5)
            b = [0.31, 0.76, 0.94][(j + 2 * q) % 3]
            fake, dur, loss, n = put(t, y, meta, r, p, e, b)
            total = refine(t, fake)
            hits = []
            for a in total:
                if a["sign"] != 1:
                    continue
                phase = abs((a["epoch"] - e + p / 2) % p - p / 2)
                drift = abs(a["period"] / p - 1) * np.ptp(t)
                if phase < dur * 0.55 and drift < dur * 1.5:
                    hits.append((a, phase, drift))
            x = next(z for z in total if z["sign"] == 1)
            if hits:
                a, phase, drift = hits[0]
                rank = a["rank"]
                retain = selected(a)
                inside = drift <= a["duration"] * 0.60
                score = a["score"]
                timing = phase * 86400
                d = drift / dur
                dp = (a["period"] - p) * 86400
                bound = 0.60 * a["duration"] * a["period"] / np.ptp(t) * 86400
            else:
                rank = 0
                retain = inside = False
                score = timing = d = dp = bound = np.nan
            row = dict(
                tic=v["tic"],
                sha=sha,
                trial=trial,
                radius_earth=r,
                p=p,
                e=e,
                impact=b,
                duration_min=dur * 1440,
                loss=loss,
                sap_loss=meta[0] * loss,
                n=n,
                primary=x["period"],
                match=rank,
                score=score,
                retained=int(retain),
                inside=int(inside),
                err_s=dp,
                bound_s=bound,
                phase_s=timing,
                drift=d,
            )
            out.append(row)
            write("emberinject.csv", out)
            print(
                trial,
                v["tic"],
                r,
                round(p, 6),
                round(dur * 1440, 2),
                round(x["period"], 6),
                rank,
                retain,
                inside,
                round(dp, 3),
                flush=True,
            )


if __name__ == "__main__":
    run("--watch" in sys.argv)
