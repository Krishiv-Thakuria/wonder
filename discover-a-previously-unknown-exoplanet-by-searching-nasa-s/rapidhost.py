"""Short-period search across masked TESS hosts, final third kept separate."""

from companions import (
    prepare,
    np,
    mad,
    masked,
    write,
    evidence,
    Path,
    sys,
    time,
    median_filter,
)
from concurrent.futures import ProcessPoolExecutor
import subprocess, io

base = Path(__file__).parent
stars = (base / "additional.tsv").read_text().splitlines()


def light(name, masks):
    t, y, s = prepare(name, masks)
    z = y - median_filter(y, 51, mode="reflect")
    sig = mad(z)
    m = abs(z) < 5 * sig
    return np.array([t[m], z[m], z[m] * 0 + sig])


def inputs(row):
    k, mask, names = row.split()
    masks = []
    for q in mask.split("|"):
        p, e, h = map(float, q.split(","))
        masks.append((p, e - 2457000, h))
    files = sorted(names.split(","))
    m = max(1, (len(files) + 1) // 3)
    return k, masks, files[:-m], files[-m:]


def run(row, split=None):
    k, masks, first, last = inputs(row)
    if split is not None:
        first, last = split
    dest = Path("ultra" if split is None else "ultralong", k + ".csv")
    if dest.exists():
        return
    start = time.time()
    train = np.hstack([light(f, masks) for f in first])
    buf = io.StringIO()
    np.savetxt(buf, train.T, fmt="%.12g")
    a = np.loadtxt(
        io.BytesIO(
            subprocess.check_output(["./rapidbox"], input=buf.getvalue().encode())
        )
    )
    predictions = []
    for sign, j in [(1, 1), (-1, 4)]:
        used = []
        rows = []
        for idx in np.argsort(-a[:, j]):
            p = a[idx, 0]
            score, e, d = a[idx, j : j + 3]
            if masked(p, masks) or any(abs(p / v - 1) < 0.0015 for v in used):
                continue
            used.append(p)
            n, pos, z, loc, sc = evidence(train, p, e, d)
            half = evidence(train, p, e + p / 2, d)[3]
            rank = min(score, sign * loc, sign * sc) - max(0, abs(half) - 2)
            rows.append(
                dict(
                    tic=k,
                    sign=sign,
                    period=p,
                    epoch=e,
                    width=d,
                    box=score,
                    n=n,
                    pos=pos if sign > 0 else n - pos,
                    ppm=sign * z,
                    local=sign * loc,
                    scatter=sign * sc,
                    half=sign * half,
                    rank=rank,
                )
            )
            if len(used) >= 32:
                break
        predictions += sorted(rows, key=lambda q: -q["rank"])[:5]
    held = np.hstack([light(f, masks) for f in last])
    for r in predictions:
        n, pos, z, loc, sc = evidence(held, r["period"], r["epoch"], r["width"])
        s = r["sign"]
        r.update(
            held_n=n,
            held_pos=pos if s > 0 else n - pos,
            held_ppm=s * z,
            held_local=s * loc,
            held_scatter=s * sc,
        )
    if predictions:
        write(str(dest), predictions)
    else:
        dest.write_text("")
    print(k, len(a), round(time.time() - start, 2), flush=True)


if __name__ == "__main__":
    Path("ultra").mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run, stars[: int(sys.argv[1])]))
