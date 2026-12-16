"""Compute the spatial moments of the selected dips across all Kepler rolls."""

from k1848pixels import source, load, write, np
from k1848 import exposure, p, e, d, P, E, D

keys = ["inside", "outside", "core", "full", "east", "north"]


def run():
    events = []
    maps = []
    rows = [r for r in source("k1848events.csv") if int(r["radius"]) == 6]
    for meta in source("k1848files.csv"):
        q = int(meta["q"])
        a = load(meta)
        t = a["t"]
        v = a["v"].astype(float)
        med = np.median(v, axis=0)
        norm = med.sum()
        loc = a["loc"]
        core = np.linalg.norm(a["xy"], axis=0) <= 1.25
        inside = a["ap"]
        for kind in ("forecast", "known", "half"):
            trial = kind != "known"
            width = d if trial else D
            other, epoch, cut = (P, E, D) if trial else (p, e, d)
            good = abs((t - epoch + other / 2) % other - other / 2) > 2 * cut + exposure
            vals = []
            for r in rows:
                if int(r["q"]) != q or r["kind"] != kind:
                    continue
                tm = float(r["time"])
                take = (abs(t - tm) < 0.25) & good
                x = t[take] - tm
                if len(x) < 9 or np.max(np.diff(x)) > 2.2 * exposure:
                    continue
                h = (
                    np.minimum(x + exposure / 2, width / 2)
                    - np.maximum(x - exposure / 2, -width / 2)
                ).clip(0, exposure) / exposure
                if h.sum() < 0.8 * width / exposure:
                    continue
                ref = abs(x) > (width + exposure) / 2
                if min(sum(ref & (x < 0)), sum(ref & (x > 0))) < 3:
                    continue
                A = np.c_[np.ones(len(x)), x * 24]
                z = A @ np.linalg.lstsq(A[ref], v[take][ref], rcond=None)[0] - v[take]
                drop = h @ z / (h @ h) / norm * 1e6
                vals.append(drop)
                out = np.r_[
                    drop[inside].sum(),
                    drop[~inside].sum(),
                    drop[core].sum(),
                    drop.sum(),
                    loc @ drop,
                ]
                events.append(
                    dict(
                        q=q,
                        kind=kind,
                        cycle=r["cycle"],
                        **dict(zip(keys, out)),
                        core_share=med[core].sum() / norm,
                        ap_share=med[inside].sum() / norm,
                    )
                )
            if not vals:
                continue
            delta = np.mean(vals, axis=0)
            for j in range(len(delta)):
                maps.append(
                    dict(
                        q=q,
                        kind=kind,
                        channel=meta["channel"],
                        pix=j,
                        inside=int(inside[j]),
                        core=int(core[j]),
                        n=len(vals),
                        east=loc[0, j],
                        north=loc[1, j],
                        fraction=med[j] / norm,
                        loss=delta[j],
                    )
                )
    write("k1848pixels.csv", events)
    write("k1848map.csv", maps)
    stats = []
    rng = np.random.default_rng(184814)
    qs = np.arange(1, 18)
    chosen = rng.integers(0, 17, (20000, 17))
    for label in ["forecast", "known", "half"]:
        subset = [r for r in events if r["kind"] == label]
        W = np.array([[r[k] for k in keys] for r in subset])
        sector = np.array([r["q"] for r in subset])
        N = np.array([(sector == j).sum() for j in qs])
        U = np.array([W[sector == j].sum(0) for j in qs])
        obs = W.mean(0)
        boot = U[chosen].sum(1) / N[chosen].sum(1)[:, None]
        xc = obs[4:] / obs[3]
        bc = boot[:, 4:] / boot[:, 3:4]
        print(label, len(subset), np.round(obs, 2), np.round(boot.std(0), 2))
        print(
            "center",
            np.round(xc, 2),
            np.round(np.percentile(bc, [16, 84], axis=0), 2),
            "nonpositive",
            sum(boot[:, 3] <= 0),
        )
        for name, m, v in zip(
            keys + ["east_arcsec", "north_arcsec"], np.r_[obs, xc], np.c_[boot, bc].T
        ):
            stats.append(
                dict(
                    kind=label,
                    n=len(subset),
                    key=name,
                    estimate=m,
                    lo=np.percentile(v, 16),
                    hi=np.percentile(v, 84),
                    nonpositive=sum(v <= 0),
                )
            )
    write("k1848region.csv", stats)


if __name__ == "__main__":
    run()
