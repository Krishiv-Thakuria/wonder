"""Repeat the full single-star wide search after independently shifting sectors."""

import resonant as rs
from search1438 import row
from resonant import np, fits, step, D, io, subprocess, ProcessPoolExecutor
import sys


def scan(seed):
    a = z.copy()
    rng = np.random.default_rng(seed)
    if seed:
        for l, r in edges:
            a[:, l:r] = np.roll(a[:, l:r], rng.integers(r - l), axis=1)
    buf = io.StringIO()
    buf.write(f"{len(times)} {len(D)}\n")
    np.savetxt(buf, a, fmt="%.5f")
    out = np.loadtxt(
        io.BytesIO(
            subprocess.check_output(["./resonant"], input=buf.getvalue().encode() + g)
        )
    )
    vals = [seed]
    for j in (0, 3):
        i = out[:, j].argmax()
        vals.extend([out[i, j], grid[i, 0], t0 + out[i, j + 1] * step])
    return vals


if __name__ == "__main__":
    import multiprocessing as mp

    rs.folder = "resonancewide"
    names = sorted(sum(rs.files(row), []))
    train = [f for f in names if f not in names[2::4]]
    if "--all" in sys.argv:
        train = names
    k, masks, _, _ = rs.inputs(row)
    t0 = fits.getheader(names[0], 1)["TSTART"] - 1
    times = np.arange(t0, fits.getheader(names[-1], 1)["TSTOP"] + 1, step)
    grid = rs.periods(masks, np.ptp(times), names[0])
    grid = grid[[not rs.masked(p, masks) for p, h in grid]]
    b = io.StringIO()
    np.savetxt(b, grid / [step, 1], fmt=["%.12f", "%d"])
    g = b.getvalue().encode()
    z = rs.series(train, masks, times)
    edges = [
        np.searchsorted(
            times, [fits.getheader(f, 1)[key] for key in ("TSTART", "TSTOP")]
        )
        for f in train
    ]
    print("seed,dip,p_dip,t_dip,rise,p_rise,t_rise", flush=True)
    with ProcessPoolExecutor(2, mp_context=mp.get_context("fork")) as pool:
        for v in pool.map(scan, range(int(sys.argv[1]) + 1)):
            print(*v, sep=",", flush=True)
