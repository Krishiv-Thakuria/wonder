"""Separate aperture extraction for the TOI-1438 duration test."""

import gzip
import sys
from hashlib import sha256
from pathlib import Path

from motion import WCS, fits
from sensitivity1438 import e, mad, names, np, p, product, write


def read(f):
    with fits.open(f) as h:
        w = WCS(h[2].header)
        x0, y0 = w.all_world2pix(280.92377224, 74.93784000, 0)
        y, x = np.indices(h[2].data.shape)
        distance = (
            np.linalg.norm(
                w.pixel_scale_matrix @ np.array([x.ravel() - x0, y.ravel() - y0]),
                axis=0,
            ).reshape(y.shape)
            * 3600
        )
        sec = h[0].header["SECTOR"]
        a = h[1].data
        v = np.column_stack(
            [a[k].astype(float) for k in ("TIME", "POS_CORR1", "POS_CORR2")]
        )
        # Simple apertures on background-subtracted pixels.
        v = np.column_stack(
            [v, *[a["FLUX"][:, distance < r].sum(1, dtype=float) for r in (32, 52)]]
        )
        v = v[(a["QUALITY"] == 0) & np.isfinite(v).all(1)]
        v[:, 3:] = 1e6 * (v[:, 3:] / np.median(v[:, 3:], axis=0) - 1)
    for i in [1, 2]:
        t = v[:, 0]
        keep = np.ones(len(t), bool)
        for j in range(3):
            if j != i:
                keep &= abs((t - e[j] + p[j] / 2) % p[j] - p[j] / 2) > 0.075
        for n in np.unique(np.rint((t - e[i]) / p[i])):
            dt = (t - e[i] - n * p[i]) * 86400
            ok = (abs(dt) < 14400) & keep
            x = dt[ok]
            if (
                min(sum(x < -4800), sum(x > 4800), sum(abs(x) < 1800)) < 16
                or min(sum((x * s > 1000) & (x * s < 3300)) for s in (+1, -1)) < 12
            ):
                continue
            Y = v[ok, 3:]
            features = np.column_stack(
                [np.ones(len(x)), x / 14400, (x / 14400) ** 2, v[ok, 1:3]]
            )
            good = abs(x) > 4800
            if np.linalg.matrix_rank(features[good]) < 5:
                continue
            for _ in range(3):
                residual = (
                    Y
                    - features @ np.linalg.lstsq(features[good], Y[good], rcond=None)[0]
                )
                s = np.maximum(mad(residual[good], scale="normal", axis=0), 100)
                # Clip only large upward excursions and extreme downward ones.
                keep2 = ((residual < 6 * s) & (residual > -6 * s - 1800)).all(axis=1)
                good &= keep2
            if (
                good.sum() < 45
                or keep2.sum() < 115
                or np.linalg.cond(features[keep2]) > 1e6
            ):
                continue
            yield np.column_stack(
                [
                    x * 0 + i,
                    x * 0 + n,
                    x * 0 + sec,
                    x,
                    residual,
                    x * 0 + s[0],
                    x * 0 + s[1],
                    v[ok, 1:3],
                ]
            )[keep2]


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
    data = []
    logs = []
    for name in sorted(names()):
        f = folder / name
        if not f.exists() and folder == Path("."):
            product(name)
        rows = list(read(f))
        logs.append(
            dict(
                name=f.name,
                sha256=sha256(f.read_bytes()).hexdigest(),
                windows=len(rows),
            )
        )
        data.extend(rows)
    with gzip.open("chordpixel.csv.gz", "wt") as h:
        np.savetxt(
            h,
            np.vstack(data),
            delimiter=",",
            fmt=["%d"] * 3 + ["%.9f"] * 7,
            header="body,cycle,sector,dt_s,small,big,small_sigma,big_sigma,pos_x,pos_y",
            comments="",
        )
    print(len(data), len(np.vstack(data)), flush=True)
    write("chordpixel_files.csv", logs)
