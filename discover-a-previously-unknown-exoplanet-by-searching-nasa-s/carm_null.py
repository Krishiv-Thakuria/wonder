"""Repeat all three CARMENES period searches after randomizing night residuals."""

from carm_search import analyze, fit, trig, np, csv, data
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

key = "J02015+637"


def prepare():
    global a, b
    a = dict(data())[key]
    t, y, s = a[:, :3].T
    t = t - t[0]
    X = np.column_stack((np.ones(len(t)), t / 365, trig(t, 1 / 24.489620414)))
    b = X @ fit(X, y, np.hypot(s, np.median(s[:36])))


def one(i):
    rng = np.random.default_rng(143955 + i)
    trial = a.copy()
    if i % 2:
        trial[:, 1] = b + (a[:, 1] - b) * rng.choice([-1, 1], len(a))
    else:
        trial[:, 1] = rng.permutation(a[:, 1])
    rows = list(analyze(key, trial))
    ranks = [r["power"] * max(0, r["gain"]) for r in rows]
    return i, i % 2, max(ranks), ranks[1]


if __name__ == "__main__":
    path = Path("velocity_trials.csv")
    if not path.exists():
        path.write_text("index,flip,maximum,second\n")
    todo = set(range(int(sys.argv[1]))) - {
        int(r["index"]) for r in csv.DictReader(path.open())
    }
    with ProcessPoolExecutor(2, initializer=prepare) as pool:
        for row in pool.map(one, sorted(todo), chunksize=8):
            with path.open("a") as f:
                print(*row, sep=",", file=f)
            if row[0] % 200 == 0:
                print(row[0], flush=True)
    score = next(
        float(r["power"]) * float(r["gain"])
        for r in csv.DictReader(open("signals.csv"))
        if r["star"] == key and r["step"] == "2"
    )
    x = np.loadtxt(path, skiprows=1, delimiter=",")
    for j in [0, 1]:
        y = x[x[:, 1] == j, 2:]
        print(
            j,
            score,
            len(y),
            (y >= score).sum(0),
            np.percentile(y, [50, 95, 99], axis=0),
        )
