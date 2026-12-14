"""Exploratory robust comparison of raw and corrected flux in two groups of sectors."""

from reserved6257 import targets, np, fits, Path, write
from scipy.ndimage import median_filter
from scipy.stats import median_abs_deviation
import sys

tic, opts, fs, masks, p, e, d = next(targets())
cadences = 240
clocks = [(p, e, d)] + [(period, epoch, h / 24) for period, epoch, h in masks]
labels = ["new", "6257.01", "6257.02"]


def fields(group):
    if group == "spoc":
        for f in sorted(fs):
            yield f
    else:
        files = sorted(
            Path(".").glob("hlsp_qlp_tess_ffi_s*-0000000237204346_tess_v01_llc.fits")
        )
        assert len(files) == 16
        for f in files:
            s = int(f.name.split("_s0")[1].split("-")[0])
            assert s in opts
            yield f


def load(f, group):
    with fits.open(f) as h:
        a = h[1].data
        sec = int(h[0].header["SECTOR"])
        cols = (
            ["PDCSAP_FLUX", "SAP_FLUX"]
            if group == "spoc"
            else ["KSPSAP_FLUX", "SAP_FLUX", "KSPSAP_FLUX_SML", "KSPSAP_FLUX_LAG"]
        )
        y = np.column_stack([a[key].astype(float) for key in cols])
        t = a["TIME"].astype(float)
        good = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(y).all(1)
        t, y = t[good], y[good]
    dt = np.median(np.diff(t))
    y = 1e6 * (y / np.median(y, axis=0) - 1)
    z = y - median_filter(y, size=(2 * int(0.23 / dt) + 1, 1), mode="nearest")
    good = (abs(z) < 8 * median_abs_deviation(z, axis=0, scale="normal")).all(1)
    return sec, t[good], y[good], dt


def mask(t, i):
    good = np.ones(len(t), bool)
    for j, (per, ep, h) in enumerate(clocks):
        if j != i:
            good &= abs((t - ep + per / 2) % per - per / 2) > max(0.10, h)
    return good


def centers(t, i):
    per, ep, h = clocks[i]
    exact = np.arange(
        np.ceil((t[0] - ep) / per * cadences),
        np.floor((t[-1] - ep) / per * cadences) + 1,
        dtype=int,
    )
    return exact, ep + exact * (per / cadences)


def measure(t, y, dt, i):
    per, ep, h = clocks[i]
    x, mid = centers(t, i)
    ll, rr = np.searchsorted(t, [mid - 2.3 * h, mid + 2.3 * h])
    vals = []
    for ix, m, l, r in zip(x, mid, ll, rr):
        u = (t[l:r] - m) / h
        if (
            min((u < -0.85).sum(), (u > 0.85).sum(), (abs(u) < 0.35).sum())
            < 0.30 * h / dt
        ):
            continue
        model = -np.clip((0.5 - abs(u)) / 0.17, 0, 1)
        design = np.column_stack([np.ones(len(u)), u, model, u * u])
        # Both background choices use identical cadences and the original fixed times.
        for par in (3, 4):
            a = design[:, :par]
            b = np.linalg.lstsq(a, y[l:r], rcond=None)[0]
            vals.append([ix // cadences, ix % cadences, par - 2, *b[2]])
    return np.array(vals)


def generate(group):
    rows = []
    for f in fields(group):
        sec, t, y, dt = load(f, group)
        print(sec, len(t), flush=True)
        for j, label in enumerate(labels):
            good = mask(t, j)
            values = measure(t[good], y[good], dt, j)
            for deg in [1, 2]:
                v = values[values[:, 2] == deg]
                if len(v) < 30:
                    continue
                cen = np.median(v[:, 3:], axis=0)
                scale = median_abs_deviation(v[:, 3:], axis=0, scale="normal")
                for a in v:
                    for name, depth, base, sig in zip(
                        ["corr", "raw", "small", "large"], a[3:], cen, scale
                    ):
                        rows.append(
                            dict(
                                group=group,
                                sector=sec,
                                clock=label,
                                deg=deg,
                                col=name,
                                cycle=int(a[0]),
                                phase=int(a[1]),
                                depth=depth,
                                bias=base,
                                scale=sig,
                            )
                        )
    return rows


def combine(rows, group):
    out = []
    for key in sorted(set((r["clock"], r["deg"], r["col"]) for r in rows)):
        parts = [r for r in rows if (r["clock"], r["deg"], r["col"]) == key]
        for j in range(cadences):
            sub = [r for r in parts if r["phase"] == j]
            if len(sub) < 3:
                continue
            y = np.array([r["depth"] - r["bias"] for r in sub])
            s = np.array([r["scale"] for r in sub])
            # Cap individual leverage. No sector can have arbitrarily large weight.
            s = np.maximum(s, 0.60 * np.median(s))
            z = np.clip(y / s, -4, 4)
            w = 1 / s
            drop = np.argmax(z * w)
            others = np.arange(len(y)) != drop
            out.append(
                dict(
                    clock=key[0],
                    deg=key[1],
                    col=key[2],
                    phase=j,
                    n=len(z),
                    positive=sum(y > 0),
                    score=z @ w / np.linalg.norm(w),
                    ppm=z @ w / (w @ w),
                    drop=z[others] @ w[others] / np.linalg.norm(w[others]),
                    unweighted=y.mean(),
                    median=np.median(y),
                )
            )
        v = [r for r in out if (r["clock"], r["deg"], r["col"]) == key]
        if v and v[0]["phase"] == 0:
            print(
                group,
                *key,
                v[0]["n"],
                v[0]["positive"],
                *[round(v[0][k], 2) for k in ["score", "drop", "ppm", "median"]],
                1 + sum(r["score"] > v[0]["score"] for r in v),
                flush=True,
            )
    write("phases6257_" + group + ".csv", out)
    write("windows6257_" + group + ".csv", [r for r in rows if r["phase"] == 0])


if __name__ == "__main__":
    for group in sys.argv[1:] or ["spoc", "qlp"]:
        combine(generate(group), group)
