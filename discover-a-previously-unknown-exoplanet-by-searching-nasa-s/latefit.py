"""Polish each recent TESS peak locally, retaining the two signs and all ten original ranks."""

from lateprofile import (
    widths,
    read,
    write,
    cache,
    scan,
    benchmark,
    prepare,
    fits,
    standardize,
    sector,
    Path,
    np,
)
from itertools import product
import sys, time


def bank(v, rows):
    ds = np.unique([float(x["d"]) for x in rows])
    groups = []
    step = 1 / 720.0
    for fname in v["search"].split():
        t, y = prepare(fname)
        start = int(np.ceil(t[0] / step))
        ts = np.arange(start, int(t[-1] / step) + 1) * step
        raw = fits(t, y, ts, ds)
        groups.append((sector(fname), start * step, ts[-1], standardize(raw), raw))
    return groups, ds, step


def refine(r, storage):
    groups, ds, step = storage
    p, e, d, span = [float(r[x]) for x in ("p", "epoch", "d", "span")]
    index = int(np.where(ds == d)[0][0])
    # At most 0.3 duration of period drift over the entire recent baseline.
    x, y = np.meshgrid(np.arange(-5, 6) * 0.06, np.arange(-6, 7) * 0.05)
    ps = p * (1 + x.ravel() * d / span)
    es = e + y.ravel() * d
    sign = int(r["sign"])
    contributions = []
    traces = []
    for sec, start, end, z, f in groups:
        a = z[index]
        cycles = np.arange(
            int(np.floor((start - e) / p)) - 1, int(np.ceil((end - e) / p)) + 1
        )
        ticks = (es[:, None] + ps[:, None] * cycles - start) / step
        ix = np.rint(ticks).astype(int)
        mask = (ix >= 0) & (ix < len(a))
        ids = np.clip(ix, 0, len(a) - 1)
        valid = mask & (f[index, ids, 4] > 0)
        terms = sign * a[ids] * valid[:, :, None]
        contributions.append(
            np.column_stack((terms.sum(axis=1, dtype=float), valid.sum(axis=1)))
        )
        traces.append((sec, cycles, mask, ids, valid))
    stack = np.stack(contributions)
    z = stack.sum(axis=0)
    scores = z[:, :4] / np.sqrt(np.maximum(z[:, 4:], 1))
    s = 0.75 * scores[:, :2].mean(1) + 0.25 * scores[:, 2:].mean(1)
    s[z[:, 4] < 5] = -np.inf
    j = np.argmax(s)
    assert np.isfinite(s[j])
    omit = z[j] - stack[:, j]
    consistency = np.min(omit[:, :2] / np.sqrt(np.maximum(omit[:, 4:], 1)))
    # Refined clock, same sign and width, before looking at any old data.
    result = dict(
        **r,
        new_p=ps[j],
        new_e=es[j],
        value=s[j],
        weak=scores[j, :2].min(),
        linear=scores[j, 2:].min(),
        drop=consistency,
        windows=int(z[j, 4]),
    )
    events = []
    for (sec, cycles, mask, ids, valid), (_, start, end, terms, raw) in zip(
        traces, groups
    ):
        for b in np.flatnonzero(valid[j]):
            k = ids[j, b]
            events.append(
                dict(
                    tic=r["tic"],
                    rank=r["rank"],
                    sign=sign,
                    sector=sec,
                    cycle=int(cycles[b]),
                    time=start + k * step,
                    depth=sign * raw[index, k, 0],
                    sap=sign * raw[index, k, 1],
                    z=sign * terms[index, k, 0],
                    zraw=sign * terms[index, k, 1],
                )
            )
    assert len(events) == result["windows"]
    result.update(
        positive=sum(min(r["z"], r["zraw"]) > 0 for r in events),
        sectors=len(set(r["sector"] for r in events)),
    )
    return result, events


def measure(v):
    rows = scan(v)
    h = bank(v, rows)
    best = []
    ev = []
    for r in rows:
        x, z = refine(r, h)
        best.append(x)
        ev.extend(z)
    return best, ev


def run(watch):
    folder = Path("latework")
    folder.mkdir(exist_ok=True)
    pool = read("latestars.csv")
    while True:
        miss = 0
        for j, v in enumerate(pool):
            label = v["tic"]
            out = folder / (label + ".csv")
            if out.exists():
                continue
            if not all((cache / (f + ".npz")).exists() for f in v["search"].split()):
                miss += 1
                continue
            start = time.monotonic()
            if j % 4 == 1:
                write(folder / (label + ".fake"), [benchmark(v)])
            best, events = measure(v)
            write(folder / (label + ".events"), events)
            write(out, best)
            print(
                j,
                label,
                len(events),
                round(best[0]["new_p"], 7),
                round(best[0]["value"], 2),
                round(best[10]["value"], 2),
                round(time.monotonic() - start, 2),
                flush=True,
            )
        if (
            not watch
            or not miss
            or (
                Path("latefiles_search.csv").exists()
                and len(read("latefiles_search.csv"))
                == sum(len(r["search"].split()) for r in pool)
            )
        ):
            print("Targets waiting for files", miss, flush=True)
            break
        time.sleep(40)


if __name__ == "__main__":
    run("--watch" in sys.argv)
