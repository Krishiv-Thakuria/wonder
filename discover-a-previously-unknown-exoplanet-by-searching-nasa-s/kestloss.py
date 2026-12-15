"""Estimate a flux-loss image per crossing and its response to source displacement."""

import sys
from pathlib import Path

from scipy.stats import median_abs_deviation

from kestimage import (
    leads,
    load,
    local,
    np,
    photos,
    positions,
    read,
    response,
    write,
)

cadence = 0.020434
axis = np.arange(-4, 4.001, 0.2)
gx, gy = np.meshgrid(axis, axis)
grid = np.column_stack((gx.ravel(), gy.ravel()))


def tracks(v):
    rows = [
        dict(
            name="trial",
            p=float(v["period"]),
            e=float(v["epoch"]),
            d=float(v["hours"]) / 24,
        )
    ]
    for x in read(local("kestkoi.csv")):
        if x["kepid"] == v["kic"]:
            rows.append(
                dict(
                    name=x["kepoi_name"],
                    p=float(x["koi_period"]),
                    e=float(x["koi_time0bk"]),
                    d=float(x["koi_duration"]) / 24,
                )
            )
    return rows


def folded(t, r):
    p = r["p"]
    return abs((t - r["e"] + p * 0.5) % p - p * 0.5)


def windows(t, y, pos, r, good, shape):
    # Cubic-free baseline. Two detector pointing coordinates are optional.
    p, e, d = (r[k] for k in ("p", "e", "d"))
    t, y, pos = t[good], y[good], pos[good]
    if len(t) < 40:
        return
    span = max(0.26, min(3.6 * d, 0.64))
    for n in range(int(np.ceil((t[0] - e) / p)), int(np.floor((t[-1] - e) / p)) + 1):
        mid = e + n * p
        i, j = np.searchsorted(t, [mid - span, mid + span])
        x = t[i:j] - mid
        if min(sum(x < -d * 0.8), sum(x > d * 0.8)) < 5:
            continue
        # Integrate the box over each long cadence.
        box = (
            np.maximum(
                0,
                np.minimum(x + cadence / 2, d / 2)
                - np.maximum(x - cadence / 2, -d / 2),
            )
            / cadence
        )
        if sum(box) < 0.60 * d / cadence or sum(box > 0) < 2:
            continue
        X = np.column_stack((np.ones(len(x)), x / span))
        if shape == "point":
            loc = pos[i:j]
            X = np.column_stack((X, loc - loc.mean(0)))
        template = box - X @ np.linalg.lstsq(X, box, rcond=1.0e-8)[0]
        info = template @ template
        if info < 0.28 * d / cadence:
            continue
        yield n, mid, -template @ y[i:j] / info, info


def precision(t, y, pos, good):
    # Estimate interpixel noise on out-of-transit differences in adjacent exposures.
    ok = good[1:] & good[:-1] & (np.diff(t) < 0.021)
    if sum(ok) < 40:
        return
    z = np.diff(y, axis=0)[ok] / np.sqrt(2.0)
    s = median_abs_deviation(z, axis=0, scale="normal")
    z = np.clip(z, -6 * s, 6 * s)
    cov = np.cov(z.T)
    return np.linalg.inv(0.90 * cov + 0.10 * np.diag(cov.diagonal()))


def far(stars, year):
    offset = np.array([[u["east"], u["north"]] for u in stars])
    pm = np.array([[u["pmra"], u["pmdec"]] for u in stars])
    return offset + (year - 2011.0) * (pm - pm[0]) / 1000


def collect(v):
    k = v["kic"]
    stars = [r for r in positions(v) if r["sep"] <= 14]
    clocks = tracks(v)
    out = []
    meta = []
    result = {}
    for f in photos(k):
        data = load(f)
        if data is None:
            continue
        q, ch, xy, uv, det, J, t, y, pos, ap = data
        fn, f0, offset, err = response(ch, xy, det, J, uv, y)
        coords = far(stars, 2009 + (np.median(t) - 0.5) / 365.25)
        ref = fn(np.vstack((coords, grid)))
        inside = np.array([folded(t, r) < 1.15 * r["d"] for r in clocks])
        y = y / f0 * 1e6
        cov = precision(t, y, pos, ~inside.any(0))
        if cov is None:
            continue
        pre = ref @ cov
        den = np.einsum("ij,ij->i", ref, pre)
        meta.append(
            dict(
                kic=k,
                q=q,
                ch=ch,
                n=len(t),
                pixels=y.shape[1],
                f0=f0,
                dx=offset[0],
                dy=offset[1],
                err=err,
                contained=ref[0].sum(),
            )
        )
        for z, r in enumerate(clocks):
            good = ~np.delete(inside, z, axis=0).any(0)
            for kind in ("point", "linear"):
                vals = list(windows(t, y, pos, r, good, kind))
                if not vals:
                    continue
                sums = np.zeros(y.shape[1])
                weight = 0.0
                for n, mid, loss, info in vals:
                    coef = pre[: len(stars)] @ loss
                    sums += info * loss
                    weight += info
                    out.append(
                        dict(
                            kic=k,
                            name=r["name"],
                            kind=kind,
                            q=q,
                            cycle=n,
                            mid=mid,
                            aperture=loss[ap].sum() / ref[0, ap].sum(),
                            amplitude=coef[0] / den[0],
                            num=coef[0] * info,
                            den=den[0] * info,
                        )
                    )
                key = (r["name"], kind)
                if key not in result:
                    result[key] = np.zeros((18, 2, len(ref)))
                result[key][q] = [pre @ sums, den * weight]
    assert len(meta) >= 15
    return stars, meta, out, result


def locate(terms):
    num, den = terms
    power = np.maximum(num, 0) ** 2 / np.maximum(1.0e-30, den)
    peak = power[-len(grid) :].argmax()
    return (
        *grid[peak],
        power[-len(grid) + peak],
        num[0] / max(den[0], 1e-30),
        power[: len(power) - len(grid)],
    )


def analyze(v):
    stars, meta, out, result = collect(v)
    f = Path("locate")
    f.mkdir(exist_ok=True)
    k = v["kic"]
    write(f / (k + "stars.csv"), stars)
    write(f / (k + "meta.csv"), meta)
    write(f / (k + "windows.csv"), out)
    rows = []
    candidates = []
    for (name, kind), a in result.items():
        n = len([r for r in out if r["name"] == name and r["kind"] == kind])
        for omit in range(-1, 18):
            sums = a.sum(0)
            if omit >= 0:
                sums -= a[omit]
            east, north, top, amplitude, power = locate(sums)
            rows.append(
                dict(
                    kic=k,
                    name=name,
                    kind=kind,
                    n=n,
                    omit=omit,
                    east=east,
                    north=north,
                    gain=top - power[0],
                    amplitude=amplitude,
                    signed_score=amplitude * np.sqrt(max(0, sums[1, 0])),
                )
            )
            if omit < 0 and kind == "point":
                print(
                    k,
                    name,
                    n,
                    np.round(
                        [east, north, amplitude, rows[-1]["signed_score"], *power], 2
                    ),
                    flush=True,
                )
            for z, star in enumerate(stars):
                candidates.append(
                    dict(
                        kic=k,
                        name=name,
                        kind=kind,
                        omit=omit,
                        source=star["source"],
                        power=power[z],
                        num=sums[0, z],
                        den=sums[1, z],
                    )
                )
        if name == "trial" and kind == "point":
            num, den = a.sum(0)
            power = np.maximum(num, 0) ** 2 / np.maximum(1.0e-30, den)
            write(
                f / (k + "map.csv"),
                [
                    dict(kic=k, east=round(x, 2), north=round(y, 2), power=w)
                    for (x, y), w in zip(grid, power[-len(grid) :])
                ],
            )
    write(f / (k + "summary.csv"), rows)
    write(f / (k + "sources.csv"), candidates)


if __name__ == "__main__":
    for v in leads:
        if len(sys.argv) == 1 or v["kic"] in sys.argv[1:]:
            analyze(v)
