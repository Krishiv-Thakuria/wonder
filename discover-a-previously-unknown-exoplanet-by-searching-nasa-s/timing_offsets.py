"""Compare timings of the five isolated long events to a fitted linear ephemeris."""

from overlap import parts, shape, train, tl, pl, load, np, project
from measure import write


def analyze(q, degree, seed):
    dur, frac, amp, *dt = train(q, degree, False)
    rng = np.random.default_rng(seed)
    times = []
    grid = np.arange(-172, 173) / 1440
    for (x, y, err, n), mid in zip(q, dt):
        model = -amp * shape(x - mid, dur, frac)
        r = project(x, y - model, degree)
        X = np.vander(x, degree + 1)
        Q = np.linalg.qr(X)[0]
        # Refit translations of a fixed template after circular residual shifts.
        samples = np.column_stack(
            [model + np.roll(r, k) for k in rng.integers(len(x), size=512)]
        )
        templates = -amp * shape(x[:, None] - grid, dur, frac)
        templates -= Q @ (Q.T @ templates)
        chi2 = (templates**2).sum(0)[:, None] - 2 * (templates.T @ samples)
        times.append(grid[chi2.argmin(0)])
    samples = np.array(times)
    cycles = np.array([z[3] for z in q])
    Q = np.linalg.qr(np.vander(cycles, 2))[0]
    offsets = 1440 * (np.array(dt) - Q @ (Q.T @ dt))
    sim = 1440 * (samples - Q @ (Q.T @ samples))
    print(
        "shape",
        np.round([dur, frac, amp], 3),
        "residuals",
        offsets.round(1),
        "range",
        round(np.ptp(offsets), 1),
        "shifted range quantiles",
        np.percentile(np.ptp(sim, axis=0), [5, 50, 95]).round(1),
    )
    return offsets, sim.std(axis=1)


if __name__ == "__main__":
    a = load("146282666")
    rows = []
    for col in [2, 3]:
        for degree in (1, 2):
            for half in (0.55, 0.8):
                q = parts(a, tl, pl, [0, 25, 97, 98, 99], col, half)
                print(col, degree, half, end=" ")
                offsets, err = analyze(q, degree, 562)
                for (_, _, _, n), z, s in zip(q, offsets, err):
                    rows.append(
                        dict(
                            column=col,
                            degree=degree,
                            half=half,
                            cycle=n,
                            minutes=z,
                            resample_sd=s,
                        )
                    )
    write("longtimings.csv", rows)
