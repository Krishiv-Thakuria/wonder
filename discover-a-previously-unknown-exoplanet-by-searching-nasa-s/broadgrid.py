"""Look outside the original period ratios. Screen both signs using all available sectors."""

from resonant import (
    np,
    Path,
    stars,
    files,
    inputs,
    step,
    fits,
    D,
    masked,
    series,
    ProcessPoolExecutor,
    write,
    io,
    subprocess,
)
import resonant as rs
import csv, sys


def grid_for(ref, span, masks):
    h = fits.getheader(ref)
    R = h["RADIUS"] * 695700000
    grav = 10 ** h["LOGG"] / 100
    q = np.exp(np.arange(np.log(0.75), np.log(25), 0.022 / span))
    mask = np.ones(len(q), bool)
    for p, _, _ in masks:
        for ratio in [0.25, 1 / 3, 0.5, 2 / 3, 1, 1.5, 2, 3, 4]:
            mask &= abs(q / p / ratio - 1) >= 0.002
    q = q[mask]
    duration = q / np.pi / (grav * (q * 86400 / (2 * np.pi)) ** 2 / R) ** (1 / 3)
    sets = []
    for factor in [0.6, 1.0]:
        idx = np.argmin(abs(D[None, :] - duration[:, None] * factor), axis=1)
        ok = D[idx] < 0.13 * q
        sets.append(np.column_stack([q[ok], idx[ok]]))
    return np.unique(np.vstack(sets), axis=0)


def run(row, blocks=None):
    k, masks, _, _ = inputs(row)
    f = Path("broadgrid", k + ".csv")
    a, b, c = files(row) if blocks is None else blocks
    if f.exists() or min(len(a), len(c)) < 2:
        return
    names = sorted(a + b + c)
    t0 = fits.getheader(names[0], 1)["TSTART"] - 1
    t1 = fits.getheader(names[-1], 1)["TSTOP"] + 1
    times = np.arange(t0, t1, step)
    grid = grid_for(names[0], np.ptp(times), masks)
    rs.folder = "resonancewide"
    z = series(names, masks, times)
    buf = io.StringIO()
    buf.write(f"{len(times)} {len(D)}\n")
    np.savetxt(buf, z, fmt="%.5f")
    np.savetxt(buf, grid / [step, 1], fmt=["%.12f", "%d"])
    a = np.loadtxt(
        io.BytesIO(
            subprocess.check_output(["./resonant"], input=buf.getvalue().encode())
        )
    )
    bounds = [fits.getheader(v, 1)["TSTART"] for v in names]
    sector = np.array([int(v.split("-")[1][1:]) for v in names])
    out = []
    for j, sign in [(0, 1), (3, -1)]:
        peaks = []
        for i in np.argsort(-a[:, j]):
            p, h = grid[i]
            if any(abs(p / q - 1) < 0.001 for q in peaks):
                continue
            peaks.append(p)
            score, phase, n = a[i, j : j + 3]
            epoch = t0 + step * phase
            loc = np.rint(np.arange(phase, len(times), p / step)).astype(int)
            loc = loc[loc < len(times)]
            values = z[int(h), loc] * sign
            sec = sector[np.searchsorted(bounds, times[loc]) - 1]
            era = np.select([sec < 27, sec >= 70], [0, 2], default=1)
            count = sum(values != 0)
            scores = [
                values[era == v].sum()
                / np.sqrt(max(1, sum((era == v) & (values != 0))))
                for v in [0, 1, 2]
            ]
            out.append(
                dict(
                    tic=k,
                    sign=sign,
                    rank=len(peaks),
                    period=p,
                    epoch=epoch,
                    width=D[int(h)],
                    score=score,
                    n=count,
                    positive=sum(values > 0),
                    early=scores[0],
                    middle=scores[1],
                    late=scores[2],
                    drop=(values.sum() - values.max()) / np.sqrt(max(1, count - 1)),
                )
            )
            if len(peaks) >= 12:
                break
    write(str(f), out)
    print(k, len(grid), out[0]["score"], out[12]["score"], flush=True)


def combine(output="broadgrid.csv"):
    a = [
        r
        for p in sorted(Path("broadgrid").glob("*.csv"))
        for r in csv.DictReader(p.open())
    ]
    a.sort(key=lambda v: -float(v["score"]))
    write(output, a)
    for v in a[:12]:
        print(
            v["tic"],
            v["sign"],
            *[
                round(float(v[k]), 5)
                for k in ("period", "score", "early", "middle", "late")
            ],
        )


if __name__ == "__main__":
    if "--combine" not in sys.argv:
        Path("broadgrid").mkdir(exist_ok=True)
        with ProcessPoolExecutor(2) as pool:
            list(
                pool.map(
                    run, sorted(stars, key=lambda r: not r.startswith("229650439"))
                )
            )
    combine()
