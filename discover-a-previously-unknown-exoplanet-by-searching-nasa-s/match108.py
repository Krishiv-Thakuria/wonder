"""Form a local event score at each cadence before searching periods."""

from pixel108 import read, np, P, E


def filterbank(duration):
    t0 = 120.0
    dt = 0.020434
    z = np.zeros(round((1610 - t0) / dt))
    for t, f, core in read():
        y = f.sum(axis=1)
        v = 1e6 * (y / np.median(y) - 1)
        # Quadratic baseline from -0.55 to +0.55 days, leaving the event and a buffer out.
        scores = []
        indices = []
        for l in range(0, len(t), 500):
            u = t[l : l + 500]
            j = np.searchsorted(t, u - 0.55)[:, None] + np.arange(56)
            ok = j < len(t)
            j = np.minimum(j, len(t) - 1)
            x = t[j] - u[:, None]
            mid = ok & (abs(x) < duration / 2)
            wing = ok & (abs(x) > 0.72 * duration) & (abs(x) < 0.55)
            valid = (
                (mid.sum(1) >= 0.65 * duration / dt)
                & ((wing & (x < 0)).sum(1) >= 10)
                & ((wing & (x > 0)).sum(1) >= 10)
            )
            if not valid.any():
                continue
            x = x[valid]
            m = mid[valid]
            w = wing[valid]
            y0 = v[j[valid]]
            X = np.stack([1 + 0 * x, x, x * x], axis=-1)
            Q = X * w[:, :, None]
            b = np.linalg.solve(
                Q.transpose(0, 2, 1) @ Q, Q.transpose(0, 2, 1) @ y0[:, :, None]
            )
            r = (X @ b)[:, :, 0] - y0
            scores.extend((r * m).sum(1) / m.sum(1))
            indices.extend(np.rint((u[valid] - t0) / dt).astype(int))
        if len(scores) < 80:
            continue
        d = np.array(scores) - np.median(scores)
        s = 1.4826 * np.median(abs(d))
        z[indices] = np.clip(d / s, -4, 4)
    return z


if __name__ == "__main__":
    for d in [0.21, 0.13, 0.29]:
        z = filterbank(d)
        z.astype("<f4").tofile(f"filter{round(d * 100)}.bin")
        print(
            "duration, nonzero, reference event scores",
            d,
            np.count_nonzero(z),
            z[np.rint((E + np.arange(-6, 8) * P - 120) / 0.020434).astype(int)].round(
                2
            ),
        )
