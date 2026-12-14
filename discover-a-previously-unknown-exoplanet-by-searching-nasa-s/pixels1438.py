"""Compare archived pixel losses at the frozen time with the known transits.
Positions in arcsec east/north. Positive depths are losses. No PDCSAP inputs.
"""

from tpf1438 import names
from rv1438 import np, P, E
from motion import fits, WCS
from measure import write
import csv

tests = {
    "inner": (P, E, 0.07),
    "b": (5.1396666, 3641.839847, 1.04 / 24),
    "c": (9.4280902, 3632.101735, 1.67 / 24),
    "opposite": (P, E + P / 2, 0.07),
}


def field(f, detail=False, positions=None, clocks=tests, masked=("b", "c", "inner")):
    with fits.open(f) as h:
        sec = h[0].header["SECTOR"]
        w = WCS(h[2].header)
        m = w.pixel_scale_matrix * 3600
        x0, y0 = w.all_world2pix(*(positions or (280.92377224, 74.93784000)), 0)
        ap = (h[2].data & 2) > 0
        a = h[1].data
        t = a["TIME"].astype(float)
        u, v = a["POS_CORR1"].astype(float), a["POS_CORR2"].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t + u + v)
        phot = a["FLUX"][ok].astype(float)
        sky = np.nanmedian(a["FLUX_BKG"][ok], axis=(1, 2))
        t, u, v = t[ok], u[ok], v[ok]
    med = np.nanmedian(phot, axis=0)
    y, x = np.indices(med.shape)
    east, north = (m @ np.array([x.ravel() - x0, y.ravel() - y0])).reshape(
        (2,) + x.shape
    )
    r = np.hypot(east, north)
    good = (r <= 65) & np.isfinite(med)
    aper = [ap, r < 26, r < 36, r < 48, r < 62]
    flux = np.array([np.nansum(med[mask]) for mask in aper])
    z = np.column_stack([phot[:, good], sky])
    for label, (p, e, d) in clocks.items():
        valid = np.ones(len(t), bool)
        for key in masked:
            if key == label:
                continue
            q, h, _ = clocks[key]
            valid &= abs((t - h + q / 2) % q - q / 2) > 0.10
        for n in np.unique(np.rint((t - e) / p)):
            time = e + n * p
            sl = slice(*np.searchsorted(t, [time - 2.5 * d, time + 2.5 * d]))
            sel = valid[sl] & np.isfinite(z[sl]).all(1)
            dt = (t[sl][sel] - time) / d
            if (
                min(sum(dt < -0.85), sum(dt > 0.85), sum(abs(dt) < 0.35))
                < 0.32 * d * 720
            ):
                continue
            X = np.column_stack(
                [
                    np.ones(len(dt)),
                    dt,
                    u[sl][sel],
                    v[sl][sel],
                    -np.clip((0.5 - abs(dt)) / 0.17, 0, 1),
                ]
            )
            Y = z[sl][sel]
            keep = np.ones(len(dt), bool)
            for _ in range(3):
                coef = np.linalg.lstsq(X[keep], Y[keep], rcond=None)[0]
                res = Y - X @ coef
                sig = np.maximum(1e-7, 1.4826 * np.median(abs(res[keep]), axis=0))
                keep &= np.max(abs(res) / sig, axis=1) < 7
            if keep.sum() < 0.9 * len(dt) or np.linalg.matrix_rank(X[keep]) < 5:
                continue
            loss = np.zeros_like(med)
            loss[good] = coef[-1, :-1]
            vals = [1e6 * np.sum(loss[mask]) / s for mask, s in zip(aper, flux)]
            row = dict(
                label=label,
                sector=sec,
                cycle=int(n),
                pipeline=vals[0],
                core=vals[1],
                mid=vals[2],
                wide=vals[3],
                outer=vals[4],
                background=coef[-1, -1],
            )
            for radius in [36, 48, 62]:
                mask = (r < radius) & good
                for coord, q in [("east", east), ("north", north)]:
                    row[coord + str(radius)] = (
                        np.sum(loss[mask] * q[mask]) * 1e6 / np.sum(med[mask])
                    )
            if detail:
                covariance = np.linalg.pinv(X[keep].T @ X[keep])
                err = sig[:-1] * np.sqrt(covariance[-1, -1])
                yield row, med[good], loss[good], err, (x - x0)[good], (y - y0)[good], m
            else:
                yield row


def summarize(rows):
    for label in tests:
        a = [r for r in rows if r["label"] == label]
        s = np.array([int(v["sector"]) for v in a])

        def col(k):
            return np.array([float(v[k]) for v in a])

        y = np.column_stack(
            [col(k) for k in ["pipeline", "core", "mid", "wide", "outer", "background"]]
        )
        print(
            label,
            len(y),
            np.round(y.mean(axis=0), 4),
            np.round(y.std(axis=0, ddof=1) / np.sqrt(len(y)), 4),
        )
        if label == "opposite":
            continue
        rng = np.random.default_rng(1438)
        sectors, idx = np.unique(s, return_inverse=True)
        mult = rng.multinomial(
            len(sectors), np.full(len(sectors), 1 / len(sectors)), size=10000
        )
        for radius, which in zip(["36", "48", "62"], ["mid", "wide", "outer"]):
            weights = np.column_stack(
                [col(which), col("east" + radius), col("north" + radius)]
            )
            sims = mult @ np.array(
                [weights[idx == k].sum(0) for k in range(len(sectors))]
            )
            print(
                radius,
                np.round(weights.sum(0)[1:] / weights.sum(0)[0], 2),
                np.round(
                    np.percentile(sims[:, 1:] / sims[:, :1], [2.5, 97.5], axis=0), 2
                ),
            )


if __name__ == "__main__":
    rows = []
    for f in sorted(names()):
        rows.extend(field(f))
    write("pixels1438.csv", rows)
    summarize(rows)
