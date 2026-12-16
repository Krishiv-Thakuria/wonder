"""Inspect both eclipses using the coordinates of the light that actually disappears."""

from cinderget import base, read, write, get, target, name, fits
from emberbridge import retrieve, np
from astropy.wcs import WCS


def parameters():
    v = next(r for r in read(base / "emberoutsideinput.csv") if r["tic"] == str(target))
    return v["file"], float(v["period"]), float(v["epoch"])


def fast():
    file, p, e = parameters()
    t, y, meta, sha = retrieve(file)
    index = np.rint((t - e) / p * 200).astype(int) % 200
    out = []
    for i in range(200):
        a = y[index == i]
        out.append(
            dict(
                phase=i / 200, n=len(a), sap=np.median(a[:, 0]), pdc=np.median(a[:, 1])
            )
        )
    write("cinderphase.csv", out)
    for col in ["sap", "pdc"]:
        flux = np.array([r[col] for r in out])
        ref = np.median(flux[np.r_[30:70, 130:170]])
        for i in [0, 100]:
            span = np.arange(-25, 26)
            local = flux[(i + span) % 200]
            trough = np.median(local[abs(span) <= 2])
            half = (ref + trough) * 0.5
            print(
                col,
                i,
                "ref",
                round(ref, 2),
                "min",
                round(trough, 2),
                "depth",
                round(1 - trough / ref, 4),
                "width in minutes",
                round(sum(local < half) * p * 1440 / 200, 1),
            )
    print("fast", sha, meta, flush=True)


def analyze():
    file, p, e = parameters()
    stars = get()
    with fits.open(name) as hd:
        a = hd[1].data
        use = (
            (a["QUALITY"] == 0)
            & np.isfinite(a["TIME"])
            & np.isfinite(a["POS_CORR1"])
            & np.isfinite(a["POS_CORR2"])
        )
        t, y, mx, my = [
            a[f][use].astype(float) for f in ["TIME", "FLUX", "POS_CORR1", "POS_CORR2"]
        ]
        mask = hd[2].data
        W = WCS(hd[2].header)
    print("shape", y.shape, "finite", np.isfinite(y).mean())
    y = np.nan_to_num(y)
    positions = []
    for r in stars:
        ra = float(r["ra"]) + float(r["pmRA"] or 0) * 24.55 / 3.6e6 / np.cos(
            np.deg2rad(float(r["dec"]))
        )
        dec = float(r["dec"]) + float(r["pmDEC"] or 0) * 24.55 / 3.6e6
        u, v = W.world_to_pixel_values(ra, dec)
        positions.append(dict(tic=r["ID"], x=float(u), y=float(v), tmag=r["Tmag"]))
    write("cinderpixel.csv", positions)
    center = next(v for v in positions if v["tic"] == str(target))
    print("target", center)
    iy, ix = np.indices(mask.shape)
    records = []

    def diff(phase):
        c = np.rint((t - e) / p - phase).astype(int)
        dt = (t - e) / p - phase - c
        maps = []
        for cycle in np.unique(c):
            u = (c == cycle) & (abs(dt) < 0.193)
            tt = dt[u]
            left = tt < -0.11
            right = tt > 0.11
            mid = abs(tt) < 0.025
            if min(left.sum(), right.sum(), mid.sum()) < 12:
                continue
            keep = left | mid | right
            X = np.column_stack([np.ones(sum(u)), tt, mx[u], my[u], -mid.astype(float)])
            img = y[u].reshape(sum(u), -1)
            d = np.linalg.lstsq(X[keep], img[keep], rcond=1.0e-6)[0][-1].reshape(
                mask.shape
            )
            maps.append(d)
        return np.array(maps)

    for label, phase in [("first", 0.0), ("second", 0.5)]:
        maps = diff(phase)
        print(label, len(maps))
        raw = np.median(maps, axis=0)
        iy0, ix0 = np.unravel_index(np.argmax(raw), raw.shape)
        print(np.round(raw, 1))
        for r in [1.8, 2.5, 3.2]:
            window = np.hypot(iy - iy0, ix - ix0) <= r

            def center_of(a):
                v = a * window
                return np.array([(v * b).sum() / v.sum() for b in [ix, iy]])

            pos = center_of(raw)
            rng = np.random.default_rng(7231)
            res = np.stack(
                [
                    center_of(
                        np.median(maps[rng.integers(0, len(maps), len(maps))], axis=0)
                    )
                    for i in range(500)
                ]
            )
            sd = np.std(res, axis=0)
            dist = lambda v: np.hypot(v["x"] - pos[0], v["y"] - pos[1])
            print(
                label,
                r,
                np.round(pos, 3),
                np.round(sd, 3),
                round(dist(center), 3),
                [
                    (v["tic"], round(dist(v), 2), v["tmag"])
                    for v in sorted(positions, key=dist)[:3]
                ],
                flush=True,
            )
            records.append(
                dict(
                    label=label,
                    radius=r,
                    cycles=len(maps),
                    x=pos[0],
                    y=pos[1],
                    sx=sd[0],
                    sy=sd[1],
                    wd=dist(center),
                    aperture_loss=raw[(mask & 2) > 0].sum(),
                )
            )
        write(
            "cinder" + label + ".csv",
            [
                dict(x=x, y=y, loss=raw[y, x], aperture=int((mask[y, x] & 2) > 0))
                for (y, x) in np.ndindex(mask.shape)
            ],
        )
    write("cinderfit.csv", records)


if __name__ == "__main__":
    fast()
    analyze()
