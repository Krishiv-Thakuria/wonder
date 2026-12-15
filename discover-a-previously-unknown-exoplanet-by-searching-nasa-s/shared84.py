"""Evaluate survey maxima with a common shift for stars observed simultaneously."""

from family import scan, rs, Path, sys, ProcessPoolExecutor
from extended import eligible, split
from broadgrid import grid_for
from time import monotonic
from concurrent.futures import as_completed


def wide(masks, span, ref):
    return grid_for(ref, span, masks)


def worker(r, reps):
    start = monotonic()
    k = r.split()[0]
    if r in eligible:
        late, early = split(r)
        blocks = (early, [], late)
    else:
        blocks = rs.files(r)
    scan(r, reps, blocks, wide, "shared" + str(reps), True)
    print("complete", k, round(monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    reps = int(sys.argv[1])
    Path("shared" + str(reps)).mkdir(exist_ok=True)
    rows = [r for r in rs.stars if min(map(len, rs.files(r)[::2])) >= 2] + eligible
    assert len(set(r.split()[0] for r in rows)) == 84
    first = ["229650439", "293954617", "391903064", "317597583"]
    rows.sort(key=lambda r: first.index(r.split()[0]) if r.split()[0] in first else 4)
    if "--test" in sys.argv:
        rows = rows[:2]
    with ProcessPoolExecutor(2) as pool:
        jobs = [pool.submit(worker, r, reps) for r in rows]
        for j in as_completed(jobs):
            j.result()
