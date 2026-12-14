"""Repeat the whole single-star period scan under two correlated-noise controls."""

from broad import inputs, load, BoxLeastSquares, np
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys


def prepare():
    global t, y, sigma, sector, grid
    t, y, sigma, sector = inputs(load("146282666")).T
    grid = 1 / np.arange(1 / 18, 1 / 0.72, 0.022 / np.ptp(t))


def one(index):
    rng = np.random.default_rng(623571 + index)
    values = y.copy()
    if index % 2:
        # Roll each sector's flux array on observed samples. Intra-sector dips remain.
        for sec in np.unique(sector):
            ix = sector == sec
            values[ix] = np.roll(y[ix], rng.integers(sum(ix)))
    else:
        # Flip signs of 2-day blocks, preserving the gaps and local dip shapes.
        j = ((t + rng.uniform(0, 2)) / 2).astype(int)
        values = y * rng.choice([-1, 1], j.max() + 1)[j]
    b = BoxLeastSquares(t, values, sigma).power(
        grid, [0.066, 0.1, 0.133, 0.166, 0.20, 0.233], oversample=4, objective="snr"
    )
    i = b.power.argmax()
    return index, index % 2, b.period[i], b.power[i]


if __name__ == "__main__":
    path = Path("blind_trials.csv")
    if not path.exists():
        path.write_text("trial,roll,period,peak\n")
    todo = set(range(int(sys.argv[1]))) - {
        int(r.split(",")[0]) for r in path.read_text().splitlines()[1:]
    }
    with ProcessPoolExecutor(2, initializer=prepare) as pool:
        for row in pool.map(one, sorted(todo)):
            with path.open("a") as f:
                f.write(",".join(str(x) for x in row) + "\n")
            if row[0] % 20 == 0:
                print(row, flush=True)
    for flag in [0, 1]:
        a = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
        b = a[a[:, 1] == flag, 3]
        if len(b):
            print(
                flag, len(b), np.percentile(b, [50, 90, 99, 100]), sum(b >= 13.218643)
            )
