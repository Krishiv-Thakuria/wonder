"""Find periods from the longest CHEOPS sequences and freeze their timing before comparison."""

from trojanflux import read, base, mask, file, fit, prepare, segments, standard, np
from beatlist import write
from collections import defaultdict
import subprocess, sys, io, gzip, hashlib
from pathlib import Path

rate = 480
widths = (0.025, 0.05, 0.1)


def sample():
    groups = defaultdict(list)
    for v in read(base / "trojanvisits.csv"):
        groups[v["tic"]].append(v)
    return {
        k: sorted(g, key=lambda v: float(v["bjd_start"]))
        for k, g in groups.items()
        if sum(float(v["bjd_end"]) - float(v["bjd_start"]) for v in g) >= 15
    }


def local(a, masks, d):
    a = a.copy()
    a[~mask(a[:, 0], masks), 4] = 1
    data = prepare(a, dict(masks="1e7,1e6,1"))
    if data is None:
        return
    start = int(np.ceil(data[0][0] * rate))
    end = int(np.floor(data[0][-1] * rate))
    y = np.full((end - start + 1, 2), -100, dtype="f4")
    ix = []
    raw = []
    for t in range(start, end + 1):
        z = fit(data, t / rate, d)
        if z is not None:
            ix.append(t - start)
            raw.append(z[3:])
    if len(ix) < 12:
        return
    r = np.array(raw)
    mu = np.median(r[:, [0, 2]], axis=0)
    scale = np.maximum(
        np.median(r[:, [1, 3]], axis=0),
        1.4826 * np.median(abs(r[:, [0, 2]] - mu), axis=0),
    )
    y[ix] = standard(r[:, [0, 2]], mu, scale)
    return start, y, dict(zip(ix, r))


def sweep(profiles, d, lo=0.4, hi=7.5):
    inc = round(d * rate / 4)
    ref = profiles[0][0]
    span = profiles[-1][0] + len(profiles[-1][1]) - ref
    step = inc / span
    buf = bytearray(
        f"{len(profiles)} {inc} 6 4 {lo * rate} {hi * rate} {step}|".encode()
    )
    for t, v, _, _ in profiles:
        buf.extend(f"{t - ref} {len(v)}|".encode())
        buf.extend(v.astype("f4").tobytes())
    data = subprocess.run(
        ["./visitgrid"], input=buf, capture_output=True, check=True
    ).stdout
    if data:
        trials = np.loadtxt(io.BytesIO(data), ndmin=2)
        return ref, trials[np.argsort(-trials[:, 3], kind="stable")]
    return ref, np.empty((0, 6))


def collect(profiles, r):
    p = float(r["period"]) * rate
    e = float(r["epoch"]) * rate
    sign = int(r["sign"])
    out = []
    for start, g, raw, key in profiles:
        left = int(np.floor((start - e) / p)) - 1
        right = int(np.ceil((start + len(g) - e) / p)) + 1
        for k in range(left, right):
            ix = int(np.floor(e + k * p + 0.5)) - start
            if ix < 0 or ix >= len(g) or g[ix, 0] < -50:
                continue
            row = dict(
                tic=r["tic"],
                sign=sign,
                file_key=key,
                mid=(start + ix) / rate,
                cycle=k,
                z1=sign * float(g[ix, 0]),
                z2=sign * float(g[ix, 1]),
            )
            if raw is not None:
                x, ex, y, ey = raw[ix]
                row.update(line=x, line_err=ex, roll=y, roll_err=ey)
            out.append(row)
    assert len(out) == int(r["n"]) == len(set(v["cycle"] for v in out))
    assert len(set(v["file_key"] for v in out)) == int(r["nv"])
    z = np.array([[v["z1"], v["z2"]] for v in out])
    weak = z.sum(0).min() / len(out) ** 0.5
    assert abs(weak - float(r["score"])) < 1e-7
    return out


def top(profiles, d, tic, masks, nkeep=10):
    ref, x = sweep(profiles, d)
    rows = []
    for sign in (1, -1):
        periods = []
        for ptick, phase, sg, t, n, nv in x[x[:, 2] == sign]:
            p = ptick / rate
            if any(abs(p / h - 1) < 0.005 for h in periods):
                continue
            if any(abs(p / float(m["pl_orbper"]) - 1) < 0.01 for m in masks):
                continue
            periods.append(p)
            r = dict(
                tic=tic,
                sign=sign,
                period=p,
                epoch=(phase + ref) / rate,
                width=d,
                score=t,
                n=int(n),
                nv=int(nv),
            )
            z = collect(profiles, r)
            rows.append((r, z))
            if len(periods) >= nkeep:
                break
    return rows


def search(tic, visits, masks, source=None):
    results = []
    for d in widths:
        series = []
        for v in visits:
            key = v["file_key"]
            if source is None:
                with np.load(file(v)) as f:
                    a = f["a"]
            else:
                a = source[key]
            parts = local(a, masks, d)
            if parts is not None:
                series.append((*parts, key))
        if len(series) < 4:
            continue
        print(
            tic,
            d,
            len(series),
            "visits",
            sum(len(g[2]) for g in series),
            "grid points",
            flush=True,
        )
        results += top(series, d, tic, masks)
    clocks = []
    events = []
    for sign in (1, -1):
        periods = []
        for r, z in sorted(results, key=lambda v: -v[0]["score"]):
            if r["sign"] != sign:
                continue
            if any(abs(r["period"] / p - 1) < 0.005 for p in periods):
                continue
            periods.append(r["period"])
            rank = len(periods)
            a = np.array([[v["z1"], v["z2"]] for v in z])
            omit = (a.sum(0) - a.max(0)).min() / np.sqrt(len(z) - 1)
            row = dict(**r, rank=rank, positive=int(sum(a.min(1) > 0)), omit=omit)
            print(
                tic,
                sign,
                rank,
                round(float(row["period"]), 6),
                row["n"],
                round(float(row["score"]), 3),
                flush=True,
            )
            clocks.append(row)
            events.extend(dict(**v, rank=rank) for v in z)
            if rank >= 5:
                break
    return clocks, events


def run():
    subset = sample()
    assert len(subset) == 5
    fields, _, _ = segments()
    result = []
    events = []
    for k, v in subset.items():
        if len(sys.argv) > 1 and k not in sys.argv:
            continue
        c, e = search(k, v, fields[k])
        result += c
        events += e
    if len(sys.argv) > 1:
        assert len(sys.argv) == 2 and sys.argv[1] in subset
        write("visitpred_" + sys.argv[1] + ".csv", result)
        write("visitevents_" + sys.argv[1] + ".csv", events)
        return
    write("visitpred.csv", result)
    write("visitevents.csv", events)
    Path("visitevents.csv.gz").write_bytes(
        gzip.compress(Path("visitevents.csv").read_bytes(), mtime=0)
    )
    sha = hashlib.sha256(Path("visitpred.csv").read_bytes()).hexdigest()
    Path("visitsha.txt").write_text(sha + "\n")
    print("forecasts", len(result), "measurements", len(events), "digest", sha)


if __name__ == "__main__":
    run()
