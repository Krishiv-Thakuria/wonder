"""Kepler-271 quarter-shuffled phase controls, conditional on a fixed period."""

from check4 import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def fold(data):
    t, q, _, f, *_ = data[:, data[2] > 1.15]
    phase = (t - e + p / 2) % p - p / 2
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True, layout="constrained")
    for ax, u, name in zip(
        axs, [0, p / 2], ["Published challenge prediction", "Half an orbit later"]
    ):
        dt = (phase - u + p / 2) % p - p / 2
        rows = []
        for n in np.unique(np.rint((t - e - u) / p)):
            i = abs(t - e - u - n * p) < 0.53
            x = dt[i]
            y = f[i]
            b = abs(x) > 0.1
            if min(sum(x < -0.1), sum(x > 0.1)) < 8:
                continue
            trend = np.polyval(np.polyfit(x[b], y[b], 1), x)
            rows.extend(zip(x * 24, (y / trend - 1) * 1e6))
        x, y = np.array(rows).T
        for j in np.arange(-6, 6.1, 0.5):
            z = y[abs(x - j) < 0.25]
            ax.errorbar(
                j, z.mean(), z.std() / np.sqrt(len(z)), fmt="o", color="#225d87", ms=3
            )
        ax.axhline(0, c="gray", lw=0.6)
        ax.axvspan(-d * 12, d * 12, color="#ffa963", alpha=0.2)
        ax.set(title=name, xlabel="Hours from predicted center")
    axs[0].set_ylabel("Relative flux (ppm)")
    fig.suptitle("Kepler-271    /    4.0901766 days    /    target pixels")
    fig.savefig("phase4.png", dpi=170)


def test(data):
    def stats(x):
        return (
            x[..., 0]
            * np.sqrt(x[..., 2] - 1)
            / np.sqrt(np.maximum(x[..., 1] * x[..., 2] - x[..., 0] ** 2, 1))
        )

    def parts(offset):
        a = measure(data, offset=offset)
        q = a[:, 1].astype(int)
        return np.stack(
            [
                np.bincount(q, weights=v, minlength=18)
                for v in [a[:, 2], a[:, 2] ** 2, np.ones(len(a))]
            ],
            axis=1,
        )

    table = np.array([parts(x) for x in np.linspace(0, p, 128, endpoint=False)])
    rng = np.random.default_rng(12453)
    trials = np.vstack(
        [
            stats(table[rng.integers(0, 128, (10000, 18)), np.arange(18)].sum(1))
            for _ in range(100)
        ]
    )
    for i in [0, 32, 64, 96]:
        z = stats(table[i].sum(0))
        print(i / 128, round(z, 3), np.sum(trials >= z), trials.size)
    obs = table[0].sum(0)
    print(
        "omit quarter statistic range",
        np.min(stats(obs - table[0])),
        np.max(stats(obs - table[0])),
    )


if __name__ == "__main__":
    data = read()
    fold(data)
    test(data)
