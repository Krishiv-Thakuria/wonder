"""Search K2 alone for additional periodic dips seen by two or more campaigns."""

from campaigns import name, read, base, write, Path, np, fits
from scipy.ndimage import median_filter
from scipy.spatial import cKDTree
from scipy.stats import median_abs_deviation
from time import monotonic
import subprocess, sys

tick = 1 / 96
widths = np.array([4, 6, 9, 13, 18, 24]) * tick
ratios = [0.25, 1 / 3, 0.5, 2 / 3, 1, 1.5, 2, 3, 4]


def mask(t, row):
    good = np.ones(len(t), bool)
    for text in row["masks"].split("|"):
        p, e, d = map(float, text.split(","))
        good &= abs((t - e + p / 2) % p - p / 2) > min(
            0.18 * p, max(0.07, d * 1.14 / 24)
        )
    return good


def pointing(t, y, xy):
    # Estimate errors that recur at the same detector position on other days.
    # Decrease the influence of points many weeks away in the neighbor search.
    smooth = median_filter(y, size=65, mode="nearest")
    residual = y - smooth
    coords = np.column_stack((xy, t / 180))
    near = cKDTree(coords).query(coords, k=80)[1]
    good = abs(t[near] - t[:, None]) > 0.40
    chosen = good & (np.cumsum(good, axis=1) <= 28)
    trend = np.nanmedian(np.where(chosen, residual[near], np.nan), axis=1)
    return y - trend


def extract(row, c, ignore_masks=False, clip=True):
    with fits.open(name(row["epic"], c)) as hd:
        h = hd[0].header
        assert int(row["epic"]) == h["KEPLERID"] and c == h["CAMPAIGN"]
        assert hd[1].header["BJDREFI"] == 2454833
        sep = (
            np.hypot(
                (h["RA_OBJ"] - float(row["ra"]))
                * np.cos(np.deg2rad(float(row["dec"]))),
                h["DEC_OBJ"] - float(row["dec"]),
            )
            * 3600
        )
        if sep > 8:
            return None, sep
        a = hd[1].data
        x = np.column_stack(
            [
                a[k]
                for k in ["TIME", "PDCSAP_FLUX", "SAP_FLUX", "POS_CORR1", "POS_CORR2"]
            ]
        ).astype(float)
        x = x[(a["SAP_QUALITY"] == 0) & np.isfinite(x).all(1)]
    # Both missions are expressed in days relative to BJD TDB 2457000.
    t = x[:, 0] - 2167.0
    ok = mask(t, row) if not ignore_masks else np.ones(len(t), bool)
    if ok.sum() < 750:
        return None, sep
    y = x[ok, 1:3]
    xy = x[ok, 3:]
    t = t[ok]
    assert np.min(np.diff(t)) > 0
    y = (y / np.median(y, axis=0) - 1) * 1.0e6
    y[:, 1] = pointing(t, y[:, 1], xy)
    if not clip:
        return (t, y), sep
    diff = y - median_filter(y, size=(31, 1), mode="nearest")
    scale = median_abs_deviation(diff, axis=0, scale="normal")
    good = (abs(diff) < 10 * np.maximum(1, scale)).all(1)
    return (t[good], y[good]), sep


def contrast(t, y, ts, d):
    c = np.vstack((np.zeros((1, 3)), np.cumsum(np.column_stack((t - t[0], y)), axis=0)))

    def segment(left, right):
        i, j = np.searchsorted(t, [ts + left * d, ts + right * d])
        return (c[j] - c[i]) / np.maximum(1, j - i)[:, None], j - i

    l, nl = segment(-1.77, -0.72)
    b, nb = segment(-0.5, 0.5)
    r, nr = segment(0.72, 1.77)
    enough = np.minimum(nl, nr) >= max(1, int(np.ceil(d * 48 * 0.45)))
    enough &= nb >= max(2, int(np.ceil(d * 48 * 0.50)))
    frac = (b[:, 0] - l[:, 0]) / np.maximum(0.2 * d, r[:, 0] - l[:, 0])
    return l[:, 1:] + frac[:, None] * (r[:, 1:] - l[:, 1:]) - b[:, 1:], enough


def standardize(a, valid):
    if valid.sum() < 150:
        return np.zeros_like(a)
    sample = a[valid]
    med = np.median(sample, axis=0)
    sd = np.maximum(1.0, median_abs_deviation(sample, axis=0, scale="normal"))
    z = np.clip((a - med) / sd, -5, 5)
    z[~valid] = 0
    return z


def blocks_for(data, origin):
    out = []
    for c, (t, y) in data.items():
        start = int((t[0] - origin) / tick)
        ts = origin + np.arange(start, 1 + int((t[-1] - origin) / tick)) * tick
        a, z = [], []
        for d in widths:
            effect, valid = contrast(t, y, ts, d)
            a.append(effect)
            z.append(standardize(effect, valid))
        z = np.array(z)
        out.append(
            dict(c=c, start=start, ts=ts, a=np.array(a), z=z, combo=z.mean(axis=-1))
        )
    return out


def grid_for(row, span):
    p = np.exp(np.arange(np.log(0.82), np.log(22.0), 0.016 / span))
    good = np.ones(len(p), bool)
    for original in map(float, row["periods"].split()):
        for factor in ratios:
            good &= abs(p / (factor * original) - 1) > 0.002
    p = p[good]
    radius, mass = float(row["radius"]), float(row["mass"])
    hours = p / np.pi * radius * 0.00465047 / (mass * (p / 365.25) ** 2) ** (1 / 3)
    options = []
    for factor in (0.66, 1.0):
        ideal = np.sqrt((factor * hours) ** 2 + (0.02043) ** 2)
        j = np.argmin(abs(np.log(ideal[:, None] / widths)), axis=1)
        use = widths[j] < 0.115 * p
        options.append(np.column_stack((p[use], j[use])))
    return np.unique(np.vstack(options), axis=0)


def scan(blocks, g):
    hdr = np.array([len(blocks), len(widths), len(g)], dtype="i4").tobytes()
    buf = bytearray(hdr)
    for b in blocks:
        buf.extend(np.array([b["start"], b["combo"].shape[1]], dtype="i4").tobytes())
        buf.extend(b["combo"].astype("f4").tobytes())
    buf.extend((g / [tick, 1]).astype("f8").tobytes())
    out = subprocess.check_output(["./twoscan"], input=buf)
    return np.frombuffer(out, dtype="f8").reshape(len(g), 6)


def events(blocks, p, width, phase, sign):
    out = []
    for b in blocks:
        n = len(b["ts"])
        first = max(int((b["start"] - phase) / (p / tick)) - 1, 0)
        cycles = np.arange(first, 2 + int((b["start"] + n) / (p / tick)))
        j = phase + np.floor(cycles * (p / tick) + 0.5).astype(int) - b["start"]
        ok = (j >= 0) & (j < n)
        for i, index in zip(cycles[ok], j[ok]):
            if b["combo"][width, index] == 0:
                continue
            z = b["z"][width, index]
            a = b["a"][width, index]
            out.append(
                dict(
                    campaign=b["c"],
                    cycle=i,
                    center=b["ts"][index],
                    corrected_ppm=a[0],
                    pointing_ppm=a[1],
                    corrected_z=z[0],
                    pointing_z=z[1],
                    combined_z=z.mean() * sign,
                )
            )
    return out


def predict(row, data, transform=None, make_blocks=blocks_for):
    origin = np.floor(min(v[0][0] for v in data.values())) - 1.0
    span = max(v[0][-1] for v in data.values()) - origin
    g = grid_for(row, span)
    blocks = make_blocks(data, origin)
    if transform is not None:
        transform(blocks)
    peaks = scan(blocks, g)
    candidates = []
    windows = []
    for sign, col in [(1, 0), (-1, 3)]:
        seen = []
        for ix in np.argsort(-peaks[:, col], kind="stable"):
            p, w = g[ix]
            strength, phase, n = peaks[ix, col : col + 3]
            if not strength:
                break
            if any(abs(p / other - 1) < 0.001 for other in seen):
                continue
            w = int(w)
            ev = events(blocks, p, w, int(phase), sign)
            assert n == len(ev)
            cols = np.array([[v["corrected_z"], v["pointing_z"]] for v in ev])
            corr, raw = sign * cols.sum(axis=0) / np.sqrt(n)
            assert abs((corr + raw) / 2 - strength) < 2e-5
            seen.append(p)
            info = dict(epic=row["epic"], tic=row["tic"], sign=sign, rank=len(seen))
            candidates.append(
                dict(
                    **info,
                    period=p,
                    epoch=origin + phase * tick,
                    width=widths[w],
                    k2_score=strength,
                    k2_corrected=corr,
                    k2_pointing=raw,
                    cycles=int(n),
                    baseline=span,
                )
            )
            windows.extend([dict(**info, **v) for v in ev])
            if len(seen) == 8:
                break
    return candidates, windows


def analyze(row):
    k = row["epic"]
    data = {}
    audit = []
    for c in map(int, row["campaigns"].split()):
        values, sep = extract(row, c)
        audit.append(
            dict(
                epic=k,
                tic=row["tic"],
                campaign=c,
                separation_arcsec=sep,
                kept=len(values[0]) if values else 0,
            )
        )
        if values is not None:
            data[c] = values
    if len(data) >= 2:
        predictions, windows = predict(row, data)
    else:
        predictions, windows = [], []
    return predictions, windows, audit


def main():
    root = Path("k2results")
    root.mkdir(exist_ok=True)
    full = read(base / "twohosts.csv")
    out, all_events, log = [], [], []
    completed = 0
    for row in full:
        k = row["epic"]
        if not all(name(k, int(c)).exists() for c in row["campaigns"].split()):
            continue
        a, b, d = (root / (k + tag + ".csv") for tag in ["", "-events", "-coverage"])
        if not d.exists():
            start = monotonic()
            predictions, windows, audit = analyze(row)
            if predictions:
                write(a, predictions)
                write(b, windows)
            write(d, audit)
            print(
                k,
                len(predictions),
                round(monotonic() - start, 2),
                [round(v["k2_score"], 2) for v in predictions if v["rank"] == 1],
                flush=True,
            )
        if a.exists():
            out.extend(read(a))
            all_events.extend(read(b))
        log.extend(read(d))
        completed += 1
    print(
        "complete",
        completed,
        "predictions",
        len(out),
        "windows",
        len(all_events),
        flush=True,
    )
    if completed == len(full) or "--final" in sys.argv:
        write("k2predictions.csv", out)
        write("k2coverage.csv", log)
        write("k2events.csv", all_events)


if __name__ == "__main__":
    main()
