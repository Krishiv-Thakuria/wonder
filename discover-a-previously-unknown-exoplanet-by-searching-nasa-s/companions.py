"""Search for additional signals after masking published TOI times.
The last chronological sector is kept separate until both signs have been ranked.
"""

from pathlib import Path
import sys, time, requests
from cohort import uniform, mad, evidence
import numpy as np
from scipy.ndimage import median_filter
from astropy.timeseries import BoxLeastSquares
from astropy.io import fits
from measure import write


def product(name):
    path = Path(name)
    if not path.exists():
        sec, k = name.split("-")[1:3]
        directory = "/".join(k[j : j + 4] for j in range(0, 16, 4))
        url = f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{sec}/{directory}/{name}"
        for delay in (2, 12, 30):
            time.sleep(delay)
            try:
                r = requests.get(url, timeout=120)
                if not r.content.startswith(b"SIMPLE"):
                    raise ValueError(r.status_code)
                from io import BytesIO

                with fits.open(BytesIO(r.content)) as hd:
                    assert hd[0].header["TICID"] == int(k)
                    assert len(hd[1].data["TIME"]) > 1000
                path.write_bytes(r.content)
                break
            except Exception as ex:
                print(name, ex, flush=True)
    if not path.exists():
        raise OSError(name)
    return path


def prepare(name, masks):
    k, t, y = uniform(product(name))
    ok = np.ones(len(t), bool)
    for p, e, h in masks:
        delta = abs((t - e + p / 2) % p - p / 2)
        ok &= delta > max(0.06, 0.9 * h / 24)
    t, y, k = t[ok], y[ok], k[ok]
    if len(t) < 400:
        raise ValueError("sparse after masking")
    z = y - median_filter(y, 179, mode="reflect")
    sig = mad(z)
    # Clip extreme deviations symmetrically before either sign search.
    ok = abs(z) < 7 * sig
    return np.array([t[ok], z[ok], np.full(sum(ok), sig)])


def masked(period, masks):
    for p, e, h in masks:
        for ratio in [1 / 4, 1 / 3, 1 / 2, 2 / 3, 1, 1.5, 2, 3, 4]:
            if abs(period / p / ratio - 1) < 0.002:
                return True
    return False


def candidates(train, masks, sign):
    t, y, s = train
    a = np.array([t, sign * y, s])
    grid = 1 / np.arange(1 / 35, 1 / 0.8, 0.014 / np.ptp(t))
    b = BoxLeastSquares(t, sign * y, s).power(
        grid, [0.055, 0.085, 0.125, 0.17, 0.225], oversample=5, objective="snr"
    )
    used = []
    out = []
    for j in np.argsort(-b.power):
        if len(used) >= 24:
            break
        p, e, d = b.period[j], b.transit_time[j], b.duration[j]
        if (
            d / p > 0.09
            or masked(p, masks)
            or any(abs(p / u - 1) < 0.003 for u in used)
        ):
            continue
        used.append(p)
        n, pos, depth, local, scatter = evidence(a, p, e, d)
        if n < 3 or pos / n < 0.55:
            continue
        half = evidence(a, p, e + p / 2, d)[3]
        rank = min(b.power[j], local, scatter) - max(0, abs(half) - 2.5)
        out.append(
            dict(
                sign=sign,
                period=p,
                epoch=e,
                width=d,
                rank=rank,
                box=b.power[j],
                n=n,
                pos=pos,
                ppm=depth,
                local=local,
                scatter=scatter,
                half=half,
            )
        )
    return sorted(out, key=lambda r: -r["rank"])[:5]


def test(a, p, e, d, sign):
    t, y, s = a
    x = (t - e + p / 2) % p - p / 2
    n = np.rint((t - e) / p)
    z = []
    for cycle in np.unique(n):
        inside = (n == cycle) & (abs(x) < d * 0.5)
        before = (n == cycle) & (x > -1.85 * d) & (x < -0.7 * d)
        after = (n == cycle) & (x < 1.85 * d) & (x > 0.7 * d)
        if (
            sum(inside) < 0.65 * d * 144
            or min(sum(before), sum(after)) < 0.42 * d * 144
        ):
            continue
        m = (y[before].mean() + y[after].mean()) / 2 - y[inside].mean()
        sig = np.median(s[inside]) * np.sqrt(
            1 / inside.sum() + 0.25 / before.sum() + 0.25 / after.sum()
        )
        z.append((sign * m, sig))
    if not z:
        return [0, 0, 0, 0]
    dep, err = np.array(z).T
    return (
        len(z),
        sum(dep > 0),
        dep.mean(),
        (dep / err**2).sum() / np.sqrt((err**-2).sum()),
    )


def run(r):
    k, ephem, names = r.split()
    outfile = Path("peaks" + k + ".csv")
    if outfile.exists():
        return
    names = names.split(",")
    masks = []
    for m in ephem.split("|"):
        p, e, h = map(float, m.split(","))
        masks.append((p, e - 2457000, h))
    train = np.hstack([prepare(name, masks) for name in names[:-1]])
    predictions = candidates(train, masks, 1) + candidates(train, masks, -1)
    held = prepare(names[-1], masks)
    for q in predictions:
        z = test(held, q["period"], q["epoch"], q["width"], q["sign"])
        q.update(dict(zip(["held_n", "held_pos", "held_ppm", "held_score"], z)))
        q["tic"] = k
    if predictions:
        write(str(outfile), predictions)
    else:
        outfile.write_text("")
    print("complete", k, len(predictions), flush=True)


def guarded(line):
    try:
        run(line)
    except Exception as exc:
        print("failed", line.split()[0], str(exc)[:100], flush=True)


if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor

    rows = Path(sys.argv[1]).read_text().splitlines()[: int(sys.argv[2])]
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(guarded, rows))
