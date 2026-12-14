"""Fit target and competing locations directly to pixel difference vectors."""

from pixels1438 import field, names, np, tests, write
from prf1438 import response, model
from scipy.optimize import least_squares
import csv
from pathlib import Path

base = Path(__file__).parent
sources = [
    v
    for v in csv.DictReader(open(base / "neighbors1438.csv"))
    if float(v["separation"]) < 53
]
east, north = np.meshgrid(np.arange(-20, 21), np.arange(-20, 21))
ng = east.size
grid = np.vstack(
    (
        np.column_stack((east.ravel(), north.ravel())),
        [[float(v["east"]), float(v["north"])] for v in sources],
    )
)


def process(f):
    z = response(f)
    start = True
    for row, med, loss, err, x, y, m in field(f, True):
        if start:
            start = False

            # Adjust model registration on the time median, never on a dip.
            def cost(q):
                u, v, a, b = q
                return (med - a * model(z, x - u, y - v) - b) / np.sqrt(
                    120 + np.maximum(med, 0)
                )

            q = least_squares(
                cost,
                [0, 0, med.sum(), 0],
                bounds=([-0.35, -0.35, 0, -200], [0.35, 0.35, 2 * med.sum(), 200]),
                loss="soft_l1",
                x_scale="jac",
            )
            u, v, flux, sky = q.x
            dx, dy = np.linalg.solve(m, grid.T)
            psf = (
                flux
                * 1e-6
                * model(z, x[None, :] - u - dx[:, None], y[None, :] - v - dy[:, None])
            )
            print(
                row["sector"], q.x.round(3), np.median(abs(q.fun)).round(2), flush=True
            )
        w = 1 / err**2
        # Profile over a constant sky change separately for each event.
        den = (psf**2 @ w) - (psf @ w) ** 2 / w.sum()
        num = psf @ (w * (loss - w @ loss / w.sum()))
        yield row["label"], row["sector"], num, den


def score(a):
    num, den = a
    return np.maximum(num, 0) ** 2 / den


def evaluate(d):
    out = []
    for label in tests:
        a = d[label]
        tot = a.sum(axis=0)
        sc = score(tot)
        np.save("map1438_" + label + ".npy", sc[:ng].reshape(east.shape))
        p = sc[:ng].argmax()
        print(
            label,
            "peak",
            grid[p],
            round(sc[p], 1),
            "at host and neighbor",
            sc[ng : ng + 2].round(1),
            flush=True,
        )
        rng = np.random.default_rng(329)
        # Cluster resample sectors, retaining correlations between nearby pixels.
        trials = rng.multinomial(len(a), np.full(len(a), 1 / len(a)), size=3000)
        both = trials @ a.reshape(len(a), -1)
        sims = both.reshape(len(trials), 2, -1)
        z = score(sims.transpose(1, 0, 2))
        loc = grid[z[:, :ng].argmax(axis=1)]
        print(
            "marginal intervals",
            np.percentile(loc, [2.5, 97.5], axis=0),
            "neighbor wins",
            sum(z[:, ng + 1] > z[:, ng]),
            flush=True,
        )
        for i, v in enumerate(sources):
            j = i + ng
            depth = sims[:, 0, j] / sims[:, 1, j]
            out.append(
                dict(
                    label=label,
                    tic=v["tic"],
                    east=v["east"],
                    north=v["north"],
                    score=sc[j],
                    amplitude_ppm=tot[0, j] / tot[1, j],
                    sd=depth.std(),
                    wins=int(sum(z[:, j] > z[:, ng])),
                )
            )
    write("locate1438.csv", out)


if __name__ == "__main__":
    d = {k: [] for k in tests}
    for f in sorted(names()):
        vals = {k: np.zeros((2, len(grid))) for k in tests}
        for label, s, num, den in process(f):
            vals[label][0] += num
            vals[label][1] += den
        for k in tests:
            d[k].append(vals[k])
    np.savez("local1438.npz", **d)
    evaluate(np.load("local1438.npz"))
