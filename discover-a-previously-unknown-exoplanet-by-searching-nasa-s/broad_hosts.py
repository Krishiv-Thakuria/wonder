"""Search the earliest and most recent seasons, reserving the middle of the time span."""

from companions import (
    np,
    Path,
    BoxLeastSquares,
    evidence,
    write,
    test,
    prepare,
    masked,
    mad,
)
from scipy.signal import fftconvolve
from scipy.fft import rfft, next_fast_len, rfftfreq
import sys, time

base = Path(__file__).parent
stars = (base / "additional.tsv").read_text().splitlines()[:32]
archive = (base / "host32files.txt").read_text().splitlines()


def files(row):
    k, mask, new = row.split()
    old = [f for f in archive if int(f.split("-")[2]) == int(k)]
    return (
        sorted(f for f in old if int(f.split("-")[1][1:]) < 27),
        sorted(new.split(",")),
        sorted(f for f in old if int(f.split("-")[1][1:]) >= 27),
    )


def clean(name, masks):
    t, y, s = prepare(name, masks)
    # Remove up to five high-amplitude Fourier components per sector.
    i = np.rint((t - t[0]) * 144).astype(int)
    v = np.zeros(i.max() + 1)
    n = next_fast_len(len(v) * 4)
    freq = rfftfreq(n, 1 / 144)
    for _ in range(5):
        sig = mad(y)
        v[i] = np.clip(y, -3 * sig, 3 * sig)
        amp = abs(rfft(v, n))
        amp[freq < 0.42] = 0
        j = np.argmax(amp)
        if amp[j] < 8 * sig * np.sqrt(len(y) / 2):
            break
        w = 2 * np.pi * freq[j] * (t - t[0])
        X = np.column_stack((np.cos(w), np.sin(w)))
        y -= X @ np.linalg.lstsq(X, v[i], rcond=None)[0]
    sig = mad(y)
    good = abs(y) < 5 * sig
    return np.array([t[good], y[good], np.full(sum(good), sig)])


def binned(a):
    t, y, s = a
    idx = np.floor((t - t.min()) * 72).astype(int)
    n = np.bincount(idx)
    ok = n > 0

    def mean(z):
        return np.bincount(idx, weights=z)[ok] / n[ok]

    return mean(t), mean(y), mean(s) / np.sqrt(n[ok])


def run(row):
    k, mask, _ = row.split()
    dest = Path("multihost") / (k + ".csv")
    if dest.exists():
        return
    first, last, middle = files(row)
    if min(len(first), len(middle)) < 2:
        return
    assert all(Path(f).exists() for f in first + last + middle)
    masks = []
    for z in mask.split("|"):
        p, e, h = map(float, z.split(","))
        masks.append((p, e - 2457000, h))

    def join(names):
        return np.hstack([clean(f, masks) for f in names])

    old, recent = join(first), join(last)
    train = np.hstack([old, recent])
    t, y, s = binned(train)
    periods = np.exp(np.arange(np.log(0.83), np.log(60), 0.032 / np.ptp(t)))
    predictions = []
    for sign in [1, -1]:
        out = []
        power = BoxLeastSquares(t, y * sign, s).power(
            periods, [0.06, 0.09, 0.135, 0.18, 0.24, 0.3], oversample=4, objective="snr"
        )
        used = []
        for j in np.argsort(-power.power):
            p, e, d = power.period[j], power.transit_time[j], power.duration[j]
            if (
                d / p > 0.085
                or masked(p, masks)
                or any(abs(p / v - 1) < 0.001 for v in used)
            ):
                continue
            if len(used) >= 40:
                break
            used.append(p)

            def ev(a, dt=0):
                return evidence(a * np.array([1, sign, 1])[:, None], p, e + dt, d)

            early, late = ev(old), ev(recent)
            if min(early[0], late[0]) < 2 or min(early[3], late[3]) < 1.5:
                continue
            count, pos, dep, loc, scat = ev(train)
            h = ev(train, p / 2)[3]
            rank = min(power.power[j], loc, scat) - max(abs(h) - 2, 0)
            out.append(
                dict(
                    tic=k,
                    sign=sign,
                    period=p,
                    epoch=e,
                    width=d,
                    training_rank=rank,
                    box=power.power[j],
                    count=count,
                    pos=pos,
                    ppm=dep,
                    local=loc,
                    scatter=scat,
                    half=h,
                    early=early[3],
                    recent=late[3],
                )
            )
        predictions += sorted(out, key=lambda r: -r["training_rank"])[:5]
    held = join(middle)
    for r in predictions:
        n, pos, z, h = test(held, r["period"], r["epoch"], r["width"], r["sign"])
        r.update(held_n=n, held_pos=pos, held_ppm=z, held_z=h)
    if predictions:
        write(str(dest), predictions)
    else:
        dest.write_text("")
    print(k, len(predictions), len(periods), flush=True)


if __name__ == "__main__":
    Path("multihost").mkdir(exist_ok=True)
    for r in stars:
        if r.split()[0] in sys.argv[1:]:
            run(r)
