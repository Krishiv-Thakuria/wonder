"""Phase sensitivity of the TOI-1670 velocity comparison and instrument influence."""

from tran import data, basis, run, base, np, csv


def compare(series, mode, trial):
    t, y, s, j = series.T
    X = np.column_stack([j == 1, j == 2, *basis(t, mode)])
    z = X / s[:, None]
    Q = np.linalg.qr(z)[0]

    def residual(b):
        return b - Q @ (Q.T @ b)

    r = residual(y / s)
    phase = 2 * np.pi * (t - trial[0]) / trial[1]
    V = residual(np.column_stack((-np.sin(phase), np.cos(phase))) / s[:, None])
    a = np.arange(2000) * 2 * np.pi / 2000
    h = V @ np.array([np.cos(a), np.sin(a)])
    score = (r @ h) / np.linalg.norm(h, axis=0)
    print(
        "K and error",
        np.round(run(series, mode, trial)[:2], 2),
        "phase fraction",
        np.mean(score >= score[0]),
        "offset at peak in days",
        round(
            (a[score.argmax()] / (2 * np.pi) + 0.5) % 1 * trial[1] - 0.5 * trial[1], 2
        ),
    )
    for k in range(3):
        ix = j == k
        print(
            "instrument n, score numerator fraction, leverage",
            sum(ix),
            round(r[ix] @ h[ix, 0] / (r @ h[:, 0]), 3),
            round(sum(h[ix, 0] ** 2) / sum(h[:, 0] ** 2), 3),
        )
    rng = np.random.default_rng(441739020)
    # Keep timestamps, uncertainties and residual magnitudes fixed, shuffle signs under the nuisance model.
    draws = rng.choice([-1, 1], size=(50000, len(r))) @ (r * h[:, 0])
    print("sign-flip exceedances", np.sum(draws >= r @ h[:, 0]), len(draws))


if __name__ == "__main__":
    data_cache = data()
    r = next(
        r
        for r in csv.DictReader(open(base / "companions10.csv"))
        if r["tic"] == "441739020"
    )
    for m in (0, 1, 2):
        compare(data_cache, m, (float(r["epoch"]), float(r["period"])))
