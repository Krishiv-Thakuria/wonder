"""Compare full survey peaks and the recovery of two injected transit depths."""

from broad import np, BoxLeastSquares, median_filter
from follow import shape
from motion import loadfile
from pathlib import Path
from measure import write
from concurrent.futures import ProcessPoolExecutor
import time, sys

base = Path(__file__).parent
old = (base / "oldfiles.txt").read_text().splitlines()


def light(files, depth, epoch):
    blocks = []
    for s, a in files:
        t, y = a[:, [0, 2]].T
        # Simulated depths are in ppm. Inject before binning and median detrending.
        phase = (t - epoch + 9.99498949 / 2) % 9.99498949 - 9.99498949 / 2
        y = y - depth * shape(phase, 0.23076, 0.11)
        idx = np.floor((t - t[0]) * 72).astype(int)
        count = np.bincount(idx)
        ok = count >= 6
        if sum(ok) < 100:
            continue
        t, y = [np.bincount(idx, weights=z)[ok] / count[ok] for z in [t, y]]
        z = y - median_filter(y, 109, mode="reflect")
        sig = 1.4826 * np.median(abs(z - np.median(z)))
        good = abs(z) < 5 * sig
        blocks.append(np.array([t[good], z[good], z[good] * 0 + sig]))
    return np.hstack(blocks)


def search(row):
    k, _, _, names = row.split()
    dest = Path("recovery") / (k + ".csv")
    paths = [Path("prior") / f for f in old if int(f.split("-")[2]) == int(k)]
    if not paths or dest.exists():
        return
    start = time.time()
    files = [loadfile(f) for f in paths + sorted(names.split(","))]
    epoch = 4000 + np.random.default_rng(int(k)).uniform(0, 9.99498949)
    rows = []
    for depth in [0, 100, 266]:
        t, y, s = light(files, depth, epoch)
        grid = 1 / np.arange(1 / 18, 1 / 0.72, 0.022 / np.ptp(t))
        for sign in [1, -1] if not depth else [1]:
            b = BoxLeastSquares(t, sign * y, s).power(
                grid,
                [0.066, 0.1, 0.133, 0.166, 0.20, 0.233],
                oversample=4,
                objective="snr",
            )
            i = b.power.argmax()
            p, e, d = b.period[i], b.transit_time[i], b.duration[i]
            predicted = (
                epoch
                + np.arange(
                    np.ceil((t.min() - epoch) / 9.99498949),
                    np.floor((t.max() - epoch) / 9.99498949) + 1,
                )
                * 9.99498949
            )
            err = max(abs((predicted - e + p / 2) % p - p / 2))
            rows.append(
                dict(
                    tic=k,
                    sectors=len(files),
                    span=np.ptp(t),
                    injected=depth,
                    epoch=epoch,
                    sign=sign,
                    period=p,
                    center=e,
                    width=d,
                    peak=b.power[i],
                    ppm=b.depth[i],
                    drift=err,
                    recovered=int(abs(p / 9.99498949 - 1) < 0.001 and err < 0.115),
                )
            )
    write(str(dest), rows)
    print(
        k,
        round(time.time() - start, 1),
        [round(float(r["peak"]), 2) for r in rows],
        flush=True,
    )


if __name__ == "__main__":
    Path("recovery").mkdir(exist_ok=True)
    rows = (
        (base / "batch.tsv")
        .read_text()
        .splitlines()[int(sys.argv[1]) : int(sys.argv[2])]
    )
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(search, rows))
