"""Long baseline discovery on mixed epochs with one recent sector withheld."""

from cohort import (
    np,
    sys,
    Path,
    whiten,
    BoxLeastSquares,
    evidence,
    write,
    ProcessPoolExecutor,
)
from sweep import binlc
import time

base = Path(__file__).parent
old = (base / "oldfiles.txt").read_text().splitlines()


def search(row):
    k, _, _, names = row.split()
    dest = Path("joint") / (k + ".csv")
    files = [Path("prior") / f for f in old if int(f.split("-")[2]) == int(k)]
    if not files or dest.exists():
        return
    assert all(f.exists() for f in files)
    start = time.time()
    recent = sorted(names.split(","))
    early = np.hstack([binlc(str(f)) for f in sorted(files)])
    early = early[:, abs(early[1]) < 5 * early[2]]
    now = np.hstack([whiten(f)[0] for f in recent[:-1]])
    if early.shape[1] < 500 or now.shape[1] < 500:
        return
    # Twenty minute bins for period finding only. Use ten minute data for local checks.
    aa = np.hstack([early, now])
    t, y, s = aa
    idx = np.floor((t - t.min()) * 72).astype(int)

    def avg(z):
        return np.bincount(idx, weights=z)[ok] / n[ok]

    n = np.bincount(idx)
    ok = n > 0
    u, v, w = avg(t), avg(y), avg(s) / np.sqrt(n[ok])
    grid = np.exp(np.arange(np.log(0.85), np.log(32), 0.036 / np.ptp(u)))
    rows = []
    for sign in (1, -1):
        b = BoxLeastSquares(u, v * sign, w).power(
            grid, [0.06, 0.09, 0.135, 0.18, 0.225], oversample=4, objective="snr"
        )
        used = []
        for j in np.argsort(-b.power):
            p, e, d = b.period[j], b.transit_time[j], b.duration[j]
            if d / p > 0.09 or any(abs(p / x - 1) < 0.002 for x in used):
                continue
            used.append(p)
            if len(used) > 25:
                break

            def test(block, epoch=e):
                return evidence(block * np.array([1, sign, 1])[:, None], p, epoch, d)

            a, c = test(early), test(now)
            if min(a[0], c[0]) < 2 or min(a[3], c[3]) < 1:
                continue
            m = test(aa)
            h = test(aa, e + p / 2)[3]
            rank = min(b.power[j], m[3], m[4]) - max(abs(h) - 2.5, 0)
            rows.append(
                dict(
                    tic=k,
                    sign=sign,
                    period=p,
                    epoch=e,
                    width=d,
                    rank=rank,
                    peak=b.power[j],
                    local=m[3],
                    scatter=m[4],
                    half=h,
                    early_n=a[0],
                    early_z=a[3],
                    early_depth=a[2],
                    now_n=c[0],
                    now_z=c[3],
                    now_depth=c[2],
                )
            )
    rows = sorted(rows, key=lambda r: -r["rank"])
    kept = [r for v in (1, -1) for r in [a for a in rows if a["sign"] == v][:5]]
    held = whiten(recent[-1])[0]
    for r in kept:
        n, pos, depth, score, _ = evidence(
            held * np.array([1, r["sign"], 1])[:, None],
            r["period"],
            r["epoch"],
            r["width"],
        )
        r.update(held_n=n, held_pos=pos, held_depth=depth, held_z=score)
    if kept:
        write(str(dest), kept)
    else:
        dest.write_text("")
    print(k, len(grid), len(kept), round(time.time() - start, 2), flush=True)


if __name__ == "__main__":
    Path("joint").mkdir(exist_ok=True)
    rows = (
        (base / "batch.tsv")
        .read_text()
        .splitlines()[int(sys.argv[1]) : int(sys.argv[2])]
    )
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(search, rows))
