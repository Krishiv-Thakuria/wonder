"""Search all covered secondary phases at the revised TOI-4298 field timing."""

from motion import loadfile, np, glob
from measure import write

P = 9.99498949
E = 4187.93096
M = 500
widths = [0.10, 0.16, 0.23, 0.30]


def sector(a):
    t, y = a[:, 0], a[:, 2]
    good = (
        abs((t - 1398.33255 + 28.896302 / 2) % 28.896302 - 28.896302 / 2) > 0.37
    ) & (abs((t - E + P / 2) % P - P / 2) > 0.20)
    t, y = t[good], y[good]
    y = np.clip(y, -3500, 3500)
    sums = np.r_[0, np.cumsum(y)]
    n = np.arange(np.floor((t.min() - E) / P), np.ceil((t.max() - E) / P))
    centers = E + (n[:, None] + np.arange(M)[None, :] / M) * P

    def avg(l, r):
        i, j = np.searchsorted(t, [centers + l, centers + r])
        return (sums[j] - sums[i]) / np.maximum(j - i, 1), j - i

    A = []
    for d in widths:
        obs, k = avg(-d / 2, d / 2)
        l, m = avg(-1.6 * d, -0.7 * d)
        r, h = avg(0.7 * d, 1.6 * d)
        ok = np.minimum(np.minimum(m, h), k) > 0.54 * 720 * d
        z = (l + r) * 0.5 - obs
        A.append(np.array([(z * ok).sum(0), ok.sum(0)]))
    return np.array(A)


def run():
    files = sorted(glob.glob("*0146282666-*_lc.fits"))
    assert len(files) == 6
    data = np.array([sector(loadfile(f)[1]) for f in files])

    def profile(tot):
        value, counts = tot[..., 0, :], tot[..., 1, :]
        scores = value / np.sqrt(np.maximum(1, counts))
        return np.where(counts >= 8, scores, np.nan)

    total = data.sum(0)
    z = profile(total)
    scales = np.nanmedian(abs(z - np.nanmedian(z, axis=1)[:, None]), axis=1) * 1.4826
    z = z / scales[:, None]
    rng = np.random.default_rng(42981)
    maximum = []
    minimum = []
    for _ in range(100):
        q = np.zeros((100, len(widths), 2, M))
        for v in data:
            indices = (np.arange(M) + rng.integers(M, size=(100, 1))) % M
            q += v[:, :, indices].transpose(2, 0, 1, 3)
        r = profile(q) / scales[None, :, None]
        maximum.extend(np.nanmax(r, axis=(1, 2)))
        minimum.extend(np.nanmin(r, axis=(1, 2)))
    rows = []
    for i, d in enumerate(widths):
        for label, j in [
            ("dip", np.nanargmax(z[i])),
            ("rise", np.nanargmin(z[i])),
            ("opposite", M // 2),
        ]:
            y, n = total[i, :, j]
            a = data[:, i, :, j]
            count = np.count_nonzero(np.sign(a[:, 0]) == np.sign(y))
            exceed = (
                sum(np.array(minimum) <= z[i, j])
                if y < 0
                else sum(np.array(maximum) >= z[i, j])
            )
            rows.append(
                dict(
                    width=d,
                    label=label,
                    phase=j / M,
                    n=int(n),
                    ppm=y / n if n else 0,
                    scale=scales[i] / np.sqrt(max(n, 1)),
                    score=z[i, j],
                    sectors=count,
                    global_exceed=exceed,
                )
            )
            print(
                d,
                label,
                j / M,
                int(n),
                round(y / max(n, 1), 1),
                round(z[i, j], 2),
                count,
                exceed,
            )
    write("secondary4298.csv", rows)


if __name__ == "__main__":
    run()
