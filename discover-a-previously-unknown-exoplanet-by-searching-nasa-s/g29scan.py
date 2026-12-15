"""Remove predictable pulsations before scanning the entire period range."""

from scipy.stats import median_abs_deviation as mad

from emberbridge import base, day, np, read, retrieve, write
from emberinject import put
from emberscan import profile, refine


def learned(t, y, width):
    _, _, dep, ok = profile(t, y, width)
    n = len(dep)
    idx = np.rint((t - t[0]) * day).astype(int)
    hits = np.bincount(idx, minlength=n)
    edge = round(width * 1.3) + int(np.ceil(width / 2))
    lag = np.arange(edge + 2, edge + 159, 5)
    lag = np.r_[-lag, lag]
    wall = max(lag)
    clock = np.arange(n)
    mask = (clock >= wall) & (clock < n - wall)
    count = np.r_[0, np.cumsum(hits == 1)]
    mask[mask] &= (count[clock[mask] + wall + 1] - count[clock[mask] - wall]) > 0.88 * (
        2 * wall + 1
    )
    ok = ok & mask
    # Only other days contribute coefficients for an event profile. A margin
    # ensures both prediction inputs and response use no point of a fit example.
    days = clock // int(day)
    phase = clock % int(day)
    arr = np.zeros((n, 2))
    arr[idx] = y
    left = np.zeros_like(dep)
    z = np.zeros_like(dep)
    for held in [0, 1]:
        learn = (days % 2 != held) & (phase > 2 * wall) & (phase < day - 2 * wall) & ok
        obs = (days % 2 == held) & ok
        ids = np.flatnonzero(learn)[::3]
        predict = np.flatnonzero(obs)
        assert len(ids) > 2000
        for col in [0, 1]:
            v = arr[:, col]
            typical = np.median(v[ids])
            scale = mad(v[ids], scale="normal")
            x = np.clip((v - typical) / scale, -5.0, 5.0)
            x[hits != 1] = 0.0
            A = np.column_stack([np.ones(len(ids)), x[ids[:, None] + lag]])
            targets = dep[ids, col]
            mid = np.median(targets)
            sd = mad(targets, scale="normal")
            penalty = np.eye(A.shape[1]) * 0.02 * len(ids)
            penalty[0, 0] = 0.0
            coef = np.linalg.solve(
                A.T @ A + penalty, A.T @ np.clip(targets, mid - 5 * sd, mid + 5 * sd)
            )
            model = coef[0] + x[predict[:, None] + lag] @ coef[1:]
            residual = targets - A @ coef
            left[predict, col] = dep[predict, col] - model - np.median(residual)
            z[predict, col] = np.clip(
                left[predict, col] / mad(residual, scale="normal"), -8.0, 8.0
            )
    v = z.mean(1)
    v[ok & (v == 0)] = 1.0e-9
    return v, z, left, ok


if __name__ == "__main__":
    import sys

    plain = "--plain" in sys.argv
    r = read(base / "g29_input.csv")[0]
    t, y, m, sha = retrieve(r["file"])
    assert sha == r["sha"]
    out = []
    for trial, radius in enumerate([0.0, 0.20, 0.30, 0.5]):
        p, e = 1.137462, t[0] + 12.504735
        if radius:
            flux, d, loss, nobs = put(t, y, m, radius, p, e, 0.42)
        else:
            flux = y
        best = refine(t, flux, profile if plain else learned)
        out.extend(dict(trial=trial, radius=radius, **q) for q in best)
        print(
            trial,
            radius,
            [
                (q["sign"], round(q["period"], 7), round(q["score"], 2))
                for q in best
                if q["rank"] <= 2
            ],
            flush=True,
        )
        write("g29plain.csv" if plain else "g29scan.csv", out)
