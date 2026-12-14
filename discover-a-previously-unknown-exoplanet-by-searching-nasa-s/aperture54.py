"""Estimate the variation in the core and faint outer pixels separately, in electrons per second per pixel."""

from extras_source import np, config, points, Path, fits, write
from motion import WCS
import sys


def measure(k, f, signal=None, known=None):
    with fits.open(f) as h:
        sec = int(h[0].header["SECTOR"])
        w = WCS(h[2].header)
        x, y = w.all_world2pix(*[h[0].header[key] for key in ["RA_OBJ", "DEC_OBJ"]], 0)
        a = h[1].data
        ok = (a["QUALITY"] == 0) & np.isfinite(
            a["TIME"] + a["POS_CORR1"] + a["POS_CORR2"]
        )
        t = a["TIME"][ok]
        flux = a["FLUX"][ok].astype(float)
        bg = a["FLUX_BKG"][ok].astype(float)
        pos = np.column_stack([a[key][ok] for key in ["POS_CORR1", "POS_CORR2"]])
    j, i = np.indices(flux.shape[1:])
    r = np.hypot(i - x, j - y)
    med = np.nanmedian(flux, axis=0)
    faint = (r > 3) & (med < np.nanpercentile(med[r > 3], 50))
    core = r < 1.5
    field = r < 3
    if faint.sum() < 8:
        return []
    curves = np.column_stack(
        [
            flux[:, core].mean(1),
            flux[:, field].mean(1),
            np.nanmedian(flux[:, faint], axis=1),
            np.nanmedian(bg[:, field], axis=1),
        ]
    )
    v = curves[:, 0] - curves[:, 2]
    z = curves[:, 1] - curves[:, 2]
    curves = np.column_stack([curves, v, z])
    p, e, d = config[k] if signal is None else signal
    clocks = [(p, e, d), (p, e + 0.12, d), (p, e + p / 2, d)]
    for per, ep, h in points(k)[1] if known is None else known:
        clocks.append((per, ep, h / 24))
    out = []
    for kind, (per, ep, h) in enumerate(clocks):
        good = np.isfinite(curves).all(1)
        for j, (pp, ee, dd) in enumerate(clocks):
            if j >= 3 and j != kind:
                good &= abs((t - ee + pp / 2) % pp - pp / 2) > max(0.1, dd)
        for n in np.unique(np.rint((t - ep) / per).astype(int)):
            u = (t - ep - n * per) / h
            idx = good & (abs(u) < 2.3)
            x = u[idx]
            if min(sum(x < -0.85), sum(x > 0.85), sum(abs(x) < 0.35)) < 0.32 * h * 720:
                continue
            A = np.column_stack(
                [np.ones(len(x)), x, pos[idx], -np.clip((0.5 - abs(x)) / 0.17, 0, 1)]
            )
            y = curves[idx]
            keep = np.ones(len(x), bool)
            for _ in range(3):
                b = np.linalg.lstsq(A[keep], y[keep], rcond=None)[0]
                err = y - A @ b
                sig = np.maximum(1.0e-5, 1.4826 * np.median(abs(err[keep]), axis=0))
                keep &= (abs(err) < 7 * sig).all(1)
            means = np.nanmedian(y, axis=0)
            out.append(
                dict(
                    tic=k,
                    sector=sec,
                    cycle=n,
                    label=["primary", "later", "half", "known", "known2"][kind],
                    core=b[-1, 0],
                    wide=b[-1, 1],
                    faint=b[-1, 2],
                    sky=b[-1, 3],
                    core_ppm=1e6 * b[-1, 0] / means[0],
                    wide_ppm=1e6 * b[-1, 1] / means[1],
                    core_diff_ppm=1e6 * b[-1, 4] / means[4],
                    wide_diff_ppm=1e6 * b[-1, 5] / means[5],
                )
            )
    return out


if __name__ == "__main__":
    rows = []
    for k in config:
        for f in points(k)[0]:
            name = f.replace("_lc.fits", "_tp.fits")
            if "--partial" in sys.argv and not Path(name).exists():
                continue
            rows.extend(measure(k, name))
        for label in ["primary", "later", "half", "known", "known2"]:
            a = np.array(
                [
                    [
                        r[key]
                        for key in [
                            "core",
                            "wide",
                            "faint",
                            "sky",
                            "core_ppm",
                            "wide_ppm",
                            "core_diff_ppm",
                            "wide_diff_ppm",
                        ]
                    ]
                    for r in rows
                    if r["tic"] == k and r["label"] == label
                ]
            )
            if len(a) > 2:
                print(
                    k,
                    label,
                    len(a),
                    a.mean(0).round(2),
                    (a.std(0, ddof=1) / np.sqrt(len(a))).round(2),
                    flush=True,
                )
    write("aperture54.csv", rows)
