"""Exercise the old-date scorer on recent observations with injected crossings only."""

from lateprofile import inject, read, write, load, widths, cache, Path, np
from latealias import makebank, resolve
import sys, time

draws = 32768


def phases(m, tic, n=draws):
    return np.vstack(
        (np.zeros(m), np.random.default_rng(6122101 + int(tic)).uniform(size=(n, m)))
    )


def simulate(v):
    p, e, d, h = inject(v)
    mid = np.median(load(v["search"].split()[0])[0])
    future = e + round((mid + 2000.0 - e) / p) * p
    # The forecast clock drifts by about 4 durations in 2,000 days.
    span = 100.0
    near = widths[np.argmin(abs(np.log(widths / d)))]
    guess = p * (1 + 0.20 * near / span)
    trial = dict(
        tic=v["tic"],
        d=near,
        new_p=guess,
        new_e=future,
        span=span,
        sign=1,
        rank=1,
        value=0,
        weak=0,
        drop=0,
    )
    bank = makebank(v, [trial], "search", (p, e, d, h))
    r, events, sim = resolve(trial, bank, phases(len(bank[1]), v["tic"]), True)
    periods = np.array([z["time"] for z in events])
    match = (
        np.median(abs((periods - e + p / 2) % p - p / 2)) / d if len(events) else np.inf
    )
    ge = np.sum(sim >= r["stat"])
    print(
        v["tic"],
        len(events),
        round(r["fixed"], 2),
        round(r["stat"], 2),
        ge,
        round(match, 3),
        flush=True,
    )
    return dict(
        **r,
        true_p=p,
        true_e=e,
        true_d=d,
        ppm=h,
        ge=ge,
        fractional_error=match,
        recovered=int(match < 0.40),
    )


def test(m):
    out = []
    for v in read("latestars.csv")[:m]:
        if not all((cache / (f + ".npz")).exists() for f in v["search"].split()):
            raise FileNotFoundError(v["tic"])
        out.append(simulate(v))
        write("lateverify.csv", out)


if __name__ == "__main__":
    test(int(sys.argv[1]))
