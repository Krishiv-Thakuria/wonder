"""Estimate the position of each loss using Kepler pixel responses and the noise covariance."""

from k1848pixels import load, source, cache, np, write
from k1848 import p, e, d, P, E, D
from kestloss import response, precision, windows, folded, grid
from k1848cal import sha256, Path


def neighbors():
    tab = source("k1848gaia.csv")
    lon = np.array([float(r["ra"]) for r in tab])
    lat = np.array([float(r["dec"]) for r in tab])
    xy = 3600 * np.c_[(lon - lon[0]) * np.cos(np.deg2rad(lat[0])), lat - lat[0]]
    pm = np.array([[float(r["pmra"] or 0), float(r["pmdec"] or 0)] for r in tab])
    drift = (pm - pm[0]) / 1000
    near = np.linalg.norm(xy, axis=1) < 18
    labels = [r["source_id"] for r, take in zip(tab, near) if take]
    print("stars", labels, xy[near], flush=True)
    return xy[near], drift[near], labels


def run():
    for r in source("k1848cal.csv"):
        assert sha256(Path(r["file"]).read_bytes()).hexdigest() == r["sha"]
    xy, drift, labels = neighbors()
    stars = len(xy)
    out = []
    tracks = [
        dict(name="forecast", p=p, e=e, d=d),
        dict(name="known", p=P, e=E, d=D),
        dict(name="half", p=p, e=e + 0.5 * p, d=d),
    ]
    cum = {}
    meta = []
    for row in source("k1848files.csv"):
        q = int(row["q"])
        a = load(row)
        with np.load(cache / ("point" + str(q) + ".npz")) as hdr:
            key = str(hdr["key"])
            det, J, pos = [hdr[k] for k in ("det", "J", "pos")]
        np.testing.assert_allclose(J @ a["xy"], a["loc"], atol=1e-7)
        good = np.isfinite(pos).all(1)
        t = a["t"][good]
        y = a["v"][good].astype(float)
        pos = pos[good]
        # Center the coordinate system on the catalog pixel location.
        fn, f0, off, err = response(key, a["xy"], det, J, np.zeros(2), y)
        when = 2009 + (np.median(t) - 0.5) / 365.25
        ref = fn(np.vstack([xy + (when - 2016) * drift, grid]))
        inside = np.array([folded(t, r) < 1.4 * r["d"] for r in tracks])
        y = y / f0 * 1e6
        cov = precision(t, y, pos, ~inside.any(0))
        pre = ref @ cov
        den = (pre * ref).sum(1)
        meta.append(
            dict(
                q=q,
                channel=key,
                n=len(t),
                dx=off[0],
                dy=off[1],
                err=err,
                flux=f0,
                ap=ref[0, a["ap"]].sum(),
                core=ref[0, np.linalg.norm(a["xy"], axis=0) <= 1.25].sum(),
            )
        )
        for j, r in enumerate(tracks):
            skip = np.delete(inside, j, axis=0).any(0)
            for fit in ("linear", "point"):
                z = list(windows(t, y, pos, r, ~skip, fit))
                if not z:
                    continue
                f, weight = np.zeros(len(den)), 0.0
                for cycle, tm, loss, w in z:
                    num = pre[:stars] @ loss * w
                    out.append(
                        dict(
                            q=q,
                            kind=r["name"],
                            fit=fit,
                            cycle=cycle,
                            time=tm,
                            depth=num[0] / (den[0] * w),
                            info=den[0] * w,
                        )
                    )
                    f += pre @ loss * w
                    weight += w
                cum.setdefault((r["name"], fit), []).append(np.array([f, den * weight]))
    write("k1848optics.csv", meta)
    write("k1848channel.csv", out)
    rng = np.random.default_rng(671882)
    profiles = []
    summary = []
    for (name, fit), a in cum.items():
        x = np.stack(a)
        u, v = x.sum(0)
        z = u / np.sqrt(v.clip(1e-20))
        i = int(np.argmax(z[stars:]))
        boot = rng.multinomial(len(x), np.full(len(x), 1.0 / len(x)), size=2000)
        f = boot @ x[:, 0, :]
        den = boot @ x[:, 1, :]
        score = f / np.sqrt(den.clip(1e-20))
        best = grid[np.argmax(score[:, stars:], axis=1)]
        amp = f[:, 0] / den[:, 0]
        summary.append(
            dict(
                kind=name,
                fit=fit,
                quarters=len(x),
                depth=u[0] / v[0],
                scatter=amp.std(),
                z=z[0],
                best=z[i + stars],
                east=grid[i, 0],
                north=grid[i, 1],
                east16=np.percentile(best[:, 0], 16),
                east84=np.percentile(best[:, 0], 84),
                north16=np.percentile(best[:, 1], 16),
                north84=np.percentile(best[:, 1], 84),
                edge=np.mean((abs(best) > 3.99).any(1)),
            )
        )
        print(
            name,
            fit,
            "depth, scatter, at target, peak",
            np.round([u[0] / v[0], amp.std(), z[0], z[i + stars]], 2),
            grid[i],
            "neighbors",
            np.round(z[1:stars], 2),
            flush=True,
        )
        for j, loc in enumerate(np.vstack([xy, grid])):
            profiles.append(
                dict(
                    kind=name,
                    fit=fit,
                    source=labels[j] if j < stars else "grid",
                    east=loc[0],
                    north=loc[1],
                    z=z[j],
                    depth=u[j] / max(v[j], 1e-20),
                )
            )
    write("k1848location.csv", summary)
    write("k1848grid.csv", profiles)


if __name__ == "__main__":
    run()
