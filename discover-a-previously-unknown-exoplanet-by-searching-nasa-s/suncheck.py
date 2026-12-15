"""Verify short-period predictions on excluded dates with a different transit statistic."""

from sunrise import (
    blind,
    controls,
    exposure,
    fft,
    manifests,
    np,
    rows_for,
    series,
    stars,
    write,
)

bins = 2048


def box(t, p, d):
    # Average an opaque box over each Kepler long exposure.
    a = abs((t + p / 2) % p - p / 2)
    return np.clip(((d + exposure) / 2 - a) / exposure, 0, min(1, d / exposure))


def parts(a, r, sign=1):
    # Fold into an evenly spaced circular array for all possible shifts.
    p, e, d = [float(r[k]) for k in ("p", "e", "width")]
    t0 = np.arange(bins) * p / bins
    g = box(t0, p, d)
    offset = 1.08 * (d + exposure)
    ref = box(t0 - offset, p, d) + box(t0 + offset, p, d)
    assert np.max(g * ref) == 0 and p > 3.2 * (d + exposure)
    shapes = fft.rfft(np.array([g, ref, g * g, ref * ref]), axis=1)
    out = []
    quarters = []
    for q, t, z, sig in a:
        j = np.rint((t - e) / p * bins).astype(int) % bins
        arr = fft.rfft(
            np.array(
                [
                    np.bincount(j, weights=w, minlength=bins)
                    for w in [np.ones(len(j)), *z.T]
                ]
            )
        )
        N, G, H, R = fft.irfft(shapes * arr[0])
        b = np.divide(N, G, out=np.zeros_like(N), where=G > 0.5)
        weight = np.where(
            (N > 1.5) & (G > 2.0) & (b > 0.16) & (b < 1.35), 1 / sig[0], 0
        )
        info = (H + b * b * R) * weight**2
        diff = (
            b * fft.irfft(shapes[1] * arr[1:]) - fft.irfft(shapes[0] * arr[1:])
        ) * sign
        # contributions in standardized units, inverse noise weight shared across channels
        v = diff * weight / sig[:, None]
        out.append(
            np.array(
                [*v, info, diff[0] * weight**2, diff[1] * weight**2, H * weight**2]
            )
        )
        quarters.append(q)
    return np.stack(out), quarters


def summ(a):
    b = a.sum(0)
    scale = np.sqrt(np.maximum(b[2], 1e-25))
    both = b[:2] / scale
    left = b[:3][None] - a[:, :3]
    leave = left[:, :2] / np.sqrt(np.maximum(left[:, 2:3], 1e-25))
    n = (a[:, 2] > 1e-19).sum(0)
    return np.where(n >= 2, np.minimum(both.min(0), leave.min((0, 1)) + 1.6), -1e6)


def summarize(a):
    b = a[:, :, 0].sum(0)
    z = b[:2] / np.sqrt(max(1e-25, b[2]))
    return {
        "stat": summ(a[:, :, :1])[0],
        "corrected": z[0],
        "raw": z[1],
        "depth": b[3] / max(b[5], 1e-25),
        "sap": b[4] / max(b[5], 1e-25),
        "nq": int((a[:, 2, 0] > 1e-19).sum()),
        "positive": int((a[:, :2, 0].min(1) > 0).sum()),
    }


def direct(series, r, terms):
    # Validate the circular correlations with native times rounded to the same grid.
    p, e, d = [float(r[k]) for k in ("p", "e", "width")]
    for k, (_, t, z, sig) in enumerate(series):
        if not terms[k, 2, 0]:
            continue
        u = np.rint((t - e) / p * bins) * p / bins
        g = box(u, p, d)
        off = 1.08 * (d + exposure)
        ref = box(u + off, p, d) + box(u - off, p, d)
        curve = ref * (g.sum() / ref.sum()) - g
        np.testing.assert_allclose(curve @ z / sig / sig[0], terms[k, :2, 0], atol=1e-8)
        np.testing.assert_allclose(
            curve @ curve / sig[0] ** 2, terms[k, 2, 0], atol=1e-10
        )


def approx(a, r):
    # Recompute the winning score at the exact barycentric times without FFT gridding.
    p, e, d = [float(r[k]) for k in ("p", "e", "width")]
    freq = np.arange(3, 32) / p
    c = np.sinc(freq * d) * np.sinc(freq * exposure)
    c[freq > 46] = 0
    F = np.zeros(29, complex)
    scale = 0
    for _, t, z, sig in a:
        v = (
            -np.clip(0.8 * z[:, 0] / sig[0] + 0.2 * z[:, 1] / sig[1], -6.0, 6.0)
            / sig[0]
        )
        F += np.exp(-2j * np.pi * freq[:, None] * (t - e)) @ v
        scale += len(t) / sig[0] ** 2
    F /= np.sqrt(scale)
    F /= np.maximum(1.0, abs(F) / 5)
    return 2 * (F.real @ c) / np.sqrt(2 * (c @ c))


def check():
    masks = stars()
    pool = manifests()
    results = []
    by = []
    for v in controls():
        k = v["kic"]
        remove = [w for w in masks[k] if w != v]
        train = series(rows_for(k, pool[k], "train"), remove)
        trial = blind(train, float(v["rho"]))
        r = trial[0]
        z = approx(train, r)
        test = series(rows_for(k, pool[k], "check"), remove)
        a, qs = parts(test, r)
        direct(test, r, a)
        s = summarize(a)
        p, e, d = [float(v[j]) for j in ("p", "t", "dur")]
        mids = np.array(
            [
                r["e"] + r["p"] * np.rint((np.median(t) - r["e"]) / r["p"])
                for _, t, _, _ in test
            ]
        )
        err = abs((mids - e + p / 2) % p - p / 2) * 1440
        results.append(
            dict(
                kic=k,
                name=v["name"],
                known=p,
                minutes=d * 60,
                ppm=v["depth"],
                estimated=r["p"],
                time=r["e"],
                duration=r["width"] * 1440,
                fft_score=r["z"],
                direct_score=z,
                max_min=err.max(),
                ntrain=len(train),
                ntest=len(qs),
                **s,
            )
        )
        for q, g in zip(qs, a):
            h = max(g[5, 0], 1e-25)
            by.append(
                {
                    "kic": k,
                    "quarter": q,
                    "depth": g[3, 0] / h,
                    "sap": g[4, 0] / h,
                    "info": h,
                }
            )
        print(
            v["name"],
            round(z - r["z"], 3),
            round(err.max(), 1),
            len(qs),
            round(s["stat"], 2),
            round(s["depth"], 1),
            flush=True,
        )
    write("suncheck.csv", results)
    write("sunquarters.csv", by)


if __name__ == "__main__":
    check()
