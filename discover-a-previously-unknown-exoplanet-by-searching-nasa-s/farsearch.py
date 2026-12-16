"""Search 48–350 days on the previously used Kepler quarter split."""

from farwindows import (
    group_data,
    np,
    Path,
    read,
    write,
    base,
    bank,
    exposure,
    sizes,
    step,
    events,
    score,
    grid,
)
import subprocess, time, sys
from collections import defaultdict


def initial(d, rho):
    lo = min(v[0] for v in d.values())
    hi = max(v[0] + len(next(iter(v[1].values()))) * exposure for v in d.values())
    span = hi - lo
    ranges = grid(rho, span)
    n = int(np.ceil(span / step)) + 2
    data = np.zeros((len(ranges), n), dtype="f4")
    for j, (w, _) in enumerate(ranges):
        for start, z in d.values():
            a = z[w]
            ix = np.arange(
                int(np.ceil((start - lo) / step)),
                int(np.floor((start - lo + (len(a) - 1) * exposure) / step)) + 1,
            )
            ids = np.rint((lo + ix * step - start) / exposure).astype(int)
            data[j, ix] = np.mean(a[ids, :2], axis=1)
    terms = np.vstack(
        [
            np.column_stack([p / step, np.full(len(p), i)])
            for i, (w, p) in enumerate(ranges)
        ]
    )
    head = np.array(
        [n, len(data), len(terms), 3, int(np.ceil(max(terms[:, 0])))], dtype="i4"
    )
    ans = subprocess.run(
        ["./phase109"],
        input=head.tobytes() + data.tobytes() + terms.tobytes(),
        stdout=subprocess.PIPE,
        check=True,
    )
    v = np.frombuffer(ans.stdout, dtype="d").reshape(-1, 2, 3)
    widths = np.array([r[0] for r in ranges])[terms[:, 1].astype(int)]
    return lo, span, terms[:, 0] * step, widths, v


def nearest(a, b):
    ratio = max(a, b) / min(a, b)
    return abs(ratio - round(ratio)) < 0.0015 * ratio


def refine(d, span, p, e, w, sgn):
    best = None
    bestscore = -1.0e8
    durations = sizes[np.abs(np.log(sizes / w)) < 0.5]
    for rate in [-0.28, -0.14, 0.0, 0.14, 0.28]:
        u = p * (1 + rate * w * exposure / span)
        if not 48 <= u <= 350:
            continue
        for f in [-0.34, -0.17, 0.0, 0.17, 0.34]:
            epoch = e + f * w * exposure
            for width in durations:
                ev = events(d, u, epoch, width)
                if len(ev) < 3:
                    continue
                a = np.array([h for _, _, h in ev])
                z = score(a, sgn)
                if z > bestscore:
                    bestscore = z
                    best = dict(
                        p=u,
                        e=epoch,
                        w=width,
                        n=len(ev),
                        quarters=len(set(q for q, _, _ in ev)),
                        training=z,
                        positive=((sgn * a[:, :2]).min(1) > 0).sum(),
                        median=sgn * np.median(a[:, 2]),
                    )
    return best


def search(k, f, m):
    d = bank(f, m)
    start, span, p, widths, z = initial(d, float(m[0]["rho"]))
    out = []
    for j, sgn in enumerate([1, -1]):
        trial = []
        chosen = []
        for i in np.argsort(-z[:, j, 0]):
            if z[i, j, 0] < 0.01:
                break
            if any(nearest(p[i], r) for r in chosen):
                continue
            chosen.append(p[i])
            v = refine(d, span, p[i], start + step * z[i, j, 1], widths[i], sgn)
            if v:
                trial.append(dict(kic=k, sign=sgn, coarse=z[i, j, 0], grid=len(p), **v))
            if len(trial) >= 7:
                break
        keep = sorted(trial, key=lambda r: -r["training"])[:4]
        out.extend(dict(rank=i + 1, **r) for i, r in enumerate(keep))
    return out


def run(b, controls=False):
    out = []
    folder = Path("fartrial" if controls else "farbank")
    folder.mkdir(exist_ok=True)
    for k, f, targets in group_data(b):
        hide = (
            [
                r
                for r in targets
                if 48 < float(r["p"]) < 350 and 80 < float(r["depth"]) < 500
            ]
            if controls
            else [None]
        )
        for row in hide:
            tag = k if not controls else row["koi"]
            file = folder / (tag + ".csv")
            tm = time.monotonic()
            if not file.exists():
                rows = search(k, f, [r for r in targets if r is not row])
                if controls:
                    p, e, w = [float(row[h]) for h in ("p", "t", "dur")]
                    for v in rows:
                        a = v["e"] + v["p"] * np.rint((850 - v["e"]) / v["p"])
                        ok = (
                            abs(v["p"] / p - 1) < 0.0015
                            and abs((a - e + p / 2) % p - p / 2) < w / 24
                        )
                        v.update(
                            koi=tag,
                            truth=p,
                            depth=row["depth"],
                            hit=int(ok and v["sign"] == 1),
                        )
                assert rows
                write(file, rows)
            v = read(file)
            out.extend(v)
            print(
                tag,
                len(v),
                *[round(float(v[0][h]), 3) for h in ("p", "training")],
                [r["rank"] for r in v if r.get("hit") == "1"],
                round(time.monotonic() - tm, 1),
                flush=True,
            )
    dest = "farcontrol" if controls else "farpred"
    if out:
        write(f"{dest}{b}.csv", out)


if __name__ == "__main__":
    for b in sys.argv[1:]:
        if b.isdigit():
            run(int(b), "--controls" in sys.argv)
