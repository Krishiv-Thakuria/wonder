"""Test local events at periods near common low-integer ratios in the masked host fields."""

from rapidhost import inputs, light, np, Path, subprocess, io, time, write, sys, masked
from companions import prepare
from broad_hosts import stars, files
from astropy.io import fits
from concurrent.futures import ProcessPoolExecutor

D = np.array([0.07, 0.105, 0.15, 0.21, 0.29])
step = 1 / 60
folder = "resonancewide" if "--wide" in sys.argv else "resonance"


def local(a, times, d):
    t, y, s = a
    sums = np.r_[0.0, np.cumsum(y)]

    def avg(l, r):
        i, j = np.searchsorted(t, [times + l, times + r])
        return (sums[j] - sums[i]) / np.maximum(1, j - i), j - i

    x, n = avg(-d / 2, d / 2)
    l, u = avg(-1.5 * d, -0.67 * d)
    r, v = avg(0.67 * d, 1.5 * d)
    ok = (n >= d * 89) & (u >= d * 57) & (v >= d * 57)
    depth = 0.5 * (l + r) - x
    center = np.median(depth[ok]) if ok.any() else 0
    scale = 1.4826 * np.median(abs(depth[ok] - center)) if ok.any() else 0
    if scale <= 0:
        return np.zeros(len(times))
    return np.where(ok, np.clip((depth - center) / scale, -4, 4), 0)


def series(names, masks, times):
    z = np.zeros((len(D), len(times)))
    for f in names:
        a = (prepare if folder == "resonancewide" else light)(f, masks)
        lo, hi = np.searchsorted(times, [a[0, 0], a[0, -1]])
        for j, d in enumerate(D):
            z[j, lo:hi] = local(a, times[lo:hi], d)
    return z


def periods(masks, span, ref):
    h = fits.getheader(ref)
    R = h["RADIUS"] * 695700000
    gravity = 10 ** h["LOGG"] / 100
    out = []
    for p, _, _ in masks:
        for ratio in [1 / 2, 2 / 3, 3 / 4, 4 / 5, 5 / 4, 4 / 3, 1.5, 2.0]:
            lower = max(1.25, p * ratio * 0.945)
            upper = min(45.0, p * ratio * 1.055)
            if lower >= upper:
                continue
            q = np.exp(np.arange(np.log(lower), np.log(upper), 0.023 / span))
            ar = (gravity * (q * 86400 / (2 * np.pi)) ** 2 / R) ** (1 / 3)
            duration = q / (np.pi * ar)
            for factor in [0.65, 1.0]:
                idx = abs(D[None, :] - factor * duration[:, None]).argmin(axis=1)
                good = D[idx] < 0.14 * q
                out.extend(zip(q[good], idx[good]))
    return np.array(sorted(set(out)))


def run(row):
    k, masks, _, _ = inputs(row)
    path = Path(folder, k + ".csv")
    if path.exists():
        return
    a, b, c = files(row)
    names = sorted(a + b + c)
    if min(len(a), len(c)) < 2 or not all(Path(f).exists() for f in names):
        return
    start = time.time()
    held = names[2::4]
    train = [f for f in names if f not in held]
    t0 = fits.getheader(names[0], 1)["TSTART"] - 1
    t1 = fits.getheader(names[-1], 1)["TSTOP"] + 1
    times = np.arange(t0, t1, step)
    grid = periods(masks, np.ptp(times), names[0])
    if not len(grid):
        return
    z = series(train, masks, times)
    buf = io.StringIO()
    buf.write(f"{len(times)} {len(D)}\n")
    np.savetxt(buf, z, fmt="%.5f")
    np.savetxt(buf, grid / [step, 1], fmt=["%.12f", "%d"])
    scans = np.loadtxt(
        io.BytesIO(
            subprocess.check_output(["./resonant"], input=buf.getvalue().encode())
        )
    )
    predictions = []
    for sign, j in [(1, 0), (-1, 3)]:
        used = []
        for i in np.argsort(-scans[:, j]):
            p, h = grid[i]
            if masked(p, masks) or any(abs(p / v - 1) < 0.001 for v in used):
                continue
            score, phase, n = scans[i, j : j + 3]
            if score <= 0:
                break
            used.append(p)
            predictions.append(
                dict(
                    tic=k,
                    sign=sign,
                    period=p,
                    epoch=t0 + phase * step,
                    width=D[int(h)],
                    score=score,
                    events=int(n),
                )
            )
            if len(used) == 10:
                break
    q = series(held, masks, times)
    for r in predictions:
        p, e, d, s = r["period"], r["epoch"], r["width"], r["sign"]
        i = np.rint((np.arange(e, t1, p) - t0) / step).astype(int)
        x = s * q[np.argmin(abs(D - d)), i[i < len(times)]]
        x = x[x != 0]
        r.update(
            test_n=len(x),
            test_pos=sum(x > 0),
            test_z=sum(x) / np.sqrt(max(len(x), 1)),
            test_drop=(sum(x) - max(x, default=0)) / np.sqrt(max(len(x) - 1, 1)),
        )
    if predictions:
        write(str(path), predictions)
    else:
        path.write_text("")
    print(k, len(grid), round(time.time() - start, 1), flush=True)


if __name__ == "__main__":
    Path(folder).mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(run, stars[: int(sys.argv[1])]))
