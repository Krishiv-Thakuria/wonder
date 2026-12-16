"""Search for short additional eclipses across two rapidly orbiting white dwarfs."""

from doubletscore import measure, inputs, direct, pos, np, tau, Path, write
from emberbridge import read, retrieve
from astropy.constants import G, M_sun, R_sun
from scipy.stats import median_abs_deviation as mad
from scipy.ndimage import median_filter
import subprocess, sys, time

files = {
    105: "tess2026164183000-s0105-0000000115013365-0307-a_fast-lc.fits",
    95: "tess2025206162959-s0095-0000000115013365-0292-a_fast-lc.fits",
    67: "tess2023181235917-s0067-0000000115013365-0261-a_fast-lc.fits",
}
pb = 0.1002087525
ep = 59410.360987 + 2400000.5 - 2457000
mass = np.array([0.375, 0.314])
rad = np.array([0.0211, 0.0203])
sep = (
    (G.value * mass.sum() * M_sun.value * (pb * 86400 / tau) ** 2) ** (1 / 3)
) / R_sun.value
chord = 0.85 * rad.mean() / sep
model = dict(pb=pb, ep=ep, ratio=mass[1] / mass.sum(), da=chord, db=chord)


def readobs(s):
    t, y, meta, h = retrieve(files[s])
    return (
        t,
        y,
        dict(
            sector=s,
            file=files[s],
            sha=h,
            samples=len(t),
            lo=t[0],
            hi=t[-1],
            crowd=meta[0],
            frac=meta[1],
        ),
    )


def clean(s, t, y):
    phase = ((t - ep) / pb + 0.25) % 0.5 - 0.25
    use = abs(phase) * pb > 3 / 1440
    # Interpolate only to build the running reference. Never score interpolated observations.
    z = np.column_stack(
        [
            v - median_filter(np.interp(t, t[use], v[use]), size=101, mode="nearest")
            for v in y.T
        ]
    )
    sd = mad(z[use], scale="normal", axis=0)
    use &= np.isfinite(z).all(1)
    for j in [30, 60]:
        ok = np.r_[np.zeros(j, dtype=bool), t[j:] - t[:-j] < 1.6 * j / 4320]
        use &= ok & np.roll(ok, -j)
    return [(s, t[use], 1000 * z[use] / sd, np.ones(2) * 1000)], sd


def periods(t):
    lo = 0.45
    hi = 3.55
    step = 0.42 * chord * pb ** (2 / 3) / (3 * np.pi * np.ptp(t))
    return np.arange(lo ** (-1 / 3), hi ** (-1 / 3), -step) ** (-3)


def fold(data):
    _, t, z, sd = data[0]
    periods0 = periods(t)
    origin = (t.min() + t.max()) / 2
    a, b = pos(t, model)
    head = np.asarray([len(t), len(periods0), -1], dtype="i4").tobytes()
    # Use ten-day numerical units per physical day to keep cmfold inside its allowed range.
    header = np.asarray([10 * pb, 1, chord, 55, 0], dtype="f8")
    blob = head + b"".join(
        np.asarray(x, dtype="f8").tobytes() for x in (header, 10 * (t - origin), a, b)
    )
    blob += (-np.clip(z / sd, -4, 4).mean(1)).astype("f4").tobytes()
    blob += (
        np.ones(len(t), dtype="f4").tobytes() + (10 * periods0).astype("f8").tobytes()
    )
    out = subprocess.run(["./cmfold"], input=blob, stdout=subprocess.PIPE, check=True)
    v = np.frombuffer(out.stdout, dtype="f8").reshape(-1, 7)
    rows = []
    for sign, col in [(1, 0), (-1, 3)]:
        top = []
        for k in np.argsort(-v[:, col]):
            p = periods0[k]
            if any(abs(p / u - 1) < 0.001 for u in top):
                continue
            nb = v[k, -1]
            e = origin + p * ((v[k, col + 1] / nb + 0.5) % 1 - 0.5)
            top.append(p)
            rows.append(
                dict(
                    sign=sign,
                    rank=len(top),
                    z=v[k, col],
                    seed=p,
                    epoch=e,
                    width=5 * p / nb,
                    trials=len(v),
                )
            )
            if len(top) >= 16:
                break
    return rows


def values(x, sign):
    # x has dimensions trial, sector, star, (SAP, PDC, weight, samples)
    stars = x.sum(1)
    allstars = stars.sum(1)

    def score(a):
        return (sign * a[..., :2]).min(-1) / np.sqrt(a[..., 2].clip(1.0e-12))

    both = score(allstars)
    weak = score(stars).min(1)
    ok = (stars[:, :, 3].min(1) >= 20) & (allstars[:, 3] >= 60)
    return np.where(ok, np.minimum(both, weak + 1.6), -1000.0), both, weak


def scan(data):
    a = inputs(data, model)[0]
    span = np.ptp(a[:, 0])
    proposals = fold(data)
    out = []
    for r in proposals:
        p, e, d = [r[k] for k in ("seed", "epoch", "width")]
        sign = r["sign"]
        x, y = np.meshgrid(np.arange(-6, 7) / 10, np.arange(-5, 6) / 15)
        choices = np.c_[p + x.ravel() * d * p / span, e + y.ravel() * d]
        sums = measure(data, model, choices)
        z, b, w = values(sums, sign)
        j = z.argmax()
        pa, ea = choices[j]
        direct_sum = direct(a, model, pa, ea)
        np.testing.assert_allclose(sums[j, 0], direct_sum, rtol=1.0e-7, atol=1.0e-7)
        out.append(
            dict(
                **r,
                p=pa,
                e=ea,
                score=z[j],
                both=b[j],
                weak=w[j],
                na=int(direct_sum[0, 3]),
                nb=int(direct_sum[1, 3]),
            )
        )
    return out


def run():
    start = time.monotonic()
    t, y, meta = readobs(105)
    data, sd = clean(105, t, y)
    print(meta, sep, chord, len(data[0][1]), len(periods(t)), sd, flush=True)
    write(
        "ashes105.csv",
        [dict(**meta, sep=sep, chord=chord, use=len(data[0][1]), raw=sd[0], pdc=sd[1])],
    )
    v = scan(data)
    write("ashesforecast.csv", v)
    for s in [1, -1]:
        for r in sorted([r for r in v if r["sign"] == s], key=lambda r: -r["score"])[
            :3
        ]:
            print(
                s,
                r["rank"],
                np.round([r[k] for k in ["p", "score", "both", "weak", "na", "nb"]], 5),
                flush=True,
            )
    print("seconds", round(time.monotonic() - start, 1))


if __name__ == "__main__":
    run()
