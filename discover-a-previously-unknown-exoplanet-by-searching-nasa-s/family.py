"""Generate shifted full-grid maxima, preserving each sector's noise and gaps."""

import resonant as rs
from resonant import (
    fits,
    Path,
    np,
    step,
    D,
    io,
    sys,
    ProcessPoolExecutor,
    subprocess,
    stars,
    write,
)


def field(item):
    line, reps = item
    scan(line, reps, rs.files(line), rs.periods, "family", False)


def scan(line, reps, blocks, grid_for, directory, shared):
    k, masks, _, _ = rs.inputs(line)
    f = Path(directory, k + ".csv")
    first, last, middle = blocks
    if min(len(first), len(middle)) < 2 or f.exists():
        return
    names = sorted(first + last + middle)
    t0 = fits.getheader(names[0], 1)["TSTART"] - 1
    times = np.arange(t0, fits.getheader(names[-1], 1)["TSTOP"] + 1, step)
    grid = grid_for(masks, np.ptp(times), names[0])
    if not len(grid):
        return
    mask = np.ones(len(grid), bool)
    for p, _, _ in masks:
        for ratio in [1 / 4, 1 / 3, 1 / 2, 2 / 3, 1, 1.5, 2, 3, 4]:
            mask &= abs(grid[:, 0] / p / ratio - 1) >= 0.002
    grid = grid[mask]
    rs.folder = "resonancewide"
    z = rs.series(names, masks, times)
    edges = [
        np.searchsorted(
            times, [fits.getheader(name, 1)[key] for key in ("TSTART", "TSTOP")]
        )
        for name in names
    ]
    buf = io.StringIO()
    buf.write(f"{len(times)} {len(D)} {len(names)} {reps} {k}\n")
    np.savetxt(buf, edges, fmt="%d")
    if shared:
        sectors = [int(f.split("-")[1][1:]) for f in names]
        assert len(set(sectors)) == len(names)
        assert all(a[1] <= b[0] for a, b in zip(edges, edges[1:]))
        buf.write(" ".join(map(str, sectors)) + "\n")
    np.savetxt(buf, z, fmt="%.5f")
    np.savetxt(buf, grid / [step, 1], fmt=["%.12f", "%d"])
    path = Path(directory, k + ".log")
    with path.open("wb") as h:
        subprocess.run(
            ["./family_scan"] + (["--shared"] if shared else []),
            input=buf.getvalue().encode(),
            stdout=h,
            check=True,
        )
    rows = []
    for rep, sign, score, i, phase, n in np.loadtxt(path):
        p, h = grid[int(i)]
        rows.append(
            dict(
                tic=k,
                rep=int(rep),
                sign=1 - 2 * int(sign),
                score=score,
                period=p,
                epoch=t0 + step * phase,
                duration=D[int(h)],
                events=int(n),
            )
        )
    print(
        k,
        rows[0]["score"],
        rows[1]["score"],
        max(r["score"] for r in rows[2:]),
        flush=True,
    )
    write(str(f), rows)


if __name__ == "__main__":
    Path("family").mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        list(
            pool.map(
                field,
                [
                    (r, int(sys.argv[1]))
                    for r in sorted(stars, key=lambda r: not r.startswith("229650439"))
                ],
            )
        )
