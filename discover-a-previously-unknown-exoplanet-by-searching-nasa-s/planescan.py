"""Physically scaled transit-duration bank for a distinct set of multi-candidate systems."""

from planeprior import fields, read, write, radius, duration
from planeshape import profile, D, np, tick
from compact109 import cache, base
from pathlib import Path
import time, subprocess, sys

factors = (0.40, 0.65, 0.96)
minimum = 0.55
maximum = 45


def predicted(v, p):
    return duration(radius(v, p), p, 0, 0.018) / 24


def coverage():
    rows = read("planecheck.csv")
    for fs in [(0.64, 1), factors]:
        err = [
            min(abs(float(v["central"]) * f / float(v["hours"]) - 1) for f in fs)
            for v in rows
        ]
        print(fs, len(rows), np.round(np.median(err), 4), sum(e <= 0.25 for e in err))
    z = []
    stars = {v["tic"]: v for v in fields()}
    for r in rows:
        p, h = float(r["period"]), float(r["hours"]) / 24
        if not minimum <= p <= maximum:
            continue
        ideal = predicted(stars[r["tic"]], p)
        w = available(p, ideal)
        if w:
            z.append(min(abs(x / h - 1) for x in w))
    print("after binning", len(z), sum(e <= 0.25 for e in z), round(np.median(z), 4))


def available(p, target):
    return sorted(
        set(
            D[np.argmin(abs(np.log(D / (target * f))))]
            for f in factors
            if D[np.argmin(abs(np.log(D / (target * f))))] < 0.13 * p
        )
    )


def grid(v, span, ignore=None):
    out = []
    for j, d in enumerate(D):
        dp = 0.34 * d / span
        p = np.exp(np.arange(np.log(minimum), np.log(maximum), dp))
        ideal = predicted(v, p)
        ok = np.zeros(len(p), bool)
        low = 0 if not j else np.sqrt(d * D[j - 1])
        high = np.inf if j == len(D) - 1 else np.sqrt(d * D[j + 1])
        for f in factors:
            ok |= (f * ideal >= low) & (f * ideal < high)
        ok &= d < 0.13 * p
        for ref in map(float, v["periods"].split()):
            if ignore is not None and abs(ref / ignore - 1) < 0.002:
                continue
            ok &= abs(p / ref - 1) > 0.002
        p = p[ok]
        if len(p):
            out.append(np.column_stack((p, np.full(len(p), j))))
    return np.vstack(out)


def best(g, z):
    head = np.array([z.shape[1], len(z), len(g), 6, 6500], dtype="i4")
    data = (
        head.tobytes()
        + np.asarray(z, "f4").tobytes()
        + (g / [tick, 1]).astype("f8").tobytes()
    )
    blob = subprocess.check_output(["./phase109"], input=data)
    return np.frombuffer(blob, dtype="f8").reshape((len(g), 6))


def source():
    return read(
        "planeknown.csv"
        if Path("planeknown.csv").is_file()
        else base / "planeknown.csv"
    )


def control(v):
    known = [
        r
        for r in source()
        if r["tic"] == v["tic"] and minimum <= float(r["period"]) <= maximum
    ]
    if not known:
        return
    return max(
        known,
        key=lambda r: (
            float(r["r"]) ** 2 * np.sqrt(float(r["hours"]) / float(r["period"]))
        ),
    )


def assembly(v, ignore=None, add=None, part="train"):
    pieces = []
    for name in v[part].split():
        data = profile(v, name, ignore, add)
        if data:
            pieces.append(data)
    if not pieces:
        return
    start = pieces[0][1][0]
    end = pieces[-1][1][-1]
    z = np.zeros((len(D), end - start + 1), dtype="f4")
    for sec, pix, x, y in pieces:
        a = x[:, :, :2].mean(2)
        # Make the two float32 projections agree on coverage even if their mean is exactly zero.
        a[(y[:, :, 4] > 0) & (a == 0) & (x[:, :, 0] != 0)] = 1.0e-15
        loc = slice(pix[0] - start, pix[-1] - start + 1)
        assert z[:, loc].max() == 0 and z[:, loc].min() == 0
        z[:, loc] = a
    return start, z


def select(v, g, h, t0):
    out = []
    for sign, q in [(1, 0), (-1, 3)]:
        used = []
        for i in np.argsort(-h[:, q], kind="stable"):
            p, j = g[i]
            score, offset, n = h[i, q : q + 3]
            if score <= 0:
                break
            if any(abs(p / ref - 1) < 0.002 for ref in used):
                continue
            used.append(p)
            epoch = (t0 + int(offset)) * tick
            out.append(
                dict(
                    tic=v["tic"],
                    toi=v["toi"],
                    sign=sign,
                    rank=len(used),
                    period=p,
                    epoch=epoch,
                    width=D[int(j)],
                    score=score,
                    n=int(n),
                )
            )
            if len(used) == 6:
                break
    return out


def run(v, hidden=False):
    ref = control(v) if hidden else None
    if hidden and not ref:
        return []
    p0 = float(ref["period"]) if ref else None
    begin = time.perf_counter()
    start, z = assembly(v, p0)
    g = grid(v, z.shape[1] * tick, p0)
    h = best(g, z)
    out = select(v, g, h, start)
    assert len(out) == 12
    print(
        v["tic"],
        v["toi"],
        int(hidden),
        len(g),
        round(time.perf_counter() - begin, 2),
        round(out[0]["period"], 6),
        round(out[0]["score"], 3),
        round(out[6]["score"], 3),
        flush=True,
    )
    if ref:
        for r in out:
            dx = abs((r["epoch"] - float(ref["epoch"]) + p0 / 2) % p0 - p0 / 2)
            r.update(
                target=ref["toi"],
                catalog_p=p0,
                catalog_epoch=ref["epoch"],
                catalog_hours=ref["hours"],
                offset=dx,
            )
    return out


def main():
    root = Path("planesearch")
    root.mkdir(exist_ok=True)
    rows = fields()
    allrows = {"pred": [], "control": []}
    for v in rows:
        if not all((cache / (f + ".npz")).is_file() for f in v["train"].split()):
            continue
        for tag in ["pred", "control"]:
            f = root / (v["tic"] + tag + ".csv")
            if not f.exists():
                if tag == "control" and not control(v):
                    continue
                vals = run(v, tag == "control")
                if vals:
                    tmp = f.with_suffix(".tmp")
                    write(tmp, vals)
                    tmp.replace(f)
            allrows[tag] += read(f)
    for k, a in allrows.items():
        if a:
            write("plane" + k + ".csv", a)
        print(k, len(a), flush=True)


if __name__ == "__main__":
    if "--check" in sys.argv:
        coverage()
    else:
        main()
