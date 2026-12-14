"""Train and freeze ten predictions per host. No held files are opened."""

from extended import eligible, split, inputs, Path
from broadgrid import (
    grid_for,
    np,
    step,
    fits,
    io,
    subprocess,
    rs,
    write,
    ProcessPoolExecutor,
)
import csv, sys, time


def train(row):
    k, masks, _, _ = inputs(row)
    dest = Path("pred54", k + ".csv")
    names, _ = split(row)
    if dest.exists() or not all(Path(f).exists() for f in names):
        return
    t0 = fits.getheader(names[0], 1)["TSTART"] - 1
    end = fits.getheader(names[-1], 1)["TSTOP"] + 1
    t = np.arange(t0, end, step)
    grid = grid_for(names[0], np.ptp(t), masks)
    rs.folder = "resonancewide"
    z = rs.series(names, masks, t)
    b = io.StringIO()
    b.write(f"{len(t)} {len(rs.D)}\n")
    np.savetxt(b, z, fmt="%.5f")
    np.savetxt(b, grid / [step, 1], fmt=["%.12f", "%d"])
    scan = np.loadtxt(
        io.BytesIO(subprocess.check_output(["./resonant"], input=b.getvalue().encode()))
    )
    records = []
    for j, sign in [(0, 1), (3, -1)]:
        chosen = []
        for i in np.argsort(-scan[:, j]):
            p, h = grid[i]
            if any(abs(p / r - 1) < 0.001 for r in chosen):
                continue
            score, phase, n = scan[i, j : j + 3]
            if n < 8:
                break
            chosen.append(p)
            records.append(
                dict(
                    tic=k,
                    sign=sign,
                    rank=len(chosen),
                    period=p,
                    epoch=t0 + phase * step,
                    duration=rs.D[int(h)],
                    score=score,
                    events=int(n),
                    sectors=len(names),
                    span=round(np.ptp(t), 3),
                )
            )
            if len(chosen) == 5:
                break
    assert len(records) == 10
    write(str(dest), records)
    print(
        k, len(names), len(grid), records[0]["score"], records[5]["score"], flush=True
    )


def combine():
    files = sorted(Path("pred54").glob("*.csv"))
    records = [r for f in files for r in csv.DictReader(f.open())]
    assert len(records) == 540
    write("predictions54.csv", records)


if __name__ == "__main__":
    Path("pred54").mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        for _ in range(500):
            todo = [
                r
                for r in eligible
                if not Path("pred54", r.split()[0] + ".csv").exists()
                and all(Path(n).exists() for n in split(r)[0])
            ]
            if todo:
                list(pool.map(train, todo))
            if len(list(Path("pred54").glob("*.csv"))) == len(eligible):
                break
            if "--wait" not in sys.argv:
                break
            if not todo:
                time.sleep(25)
    combine()
