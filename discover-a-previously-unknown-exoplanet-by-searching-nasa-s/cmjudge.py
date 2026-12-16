"""Compare frozen CM Dra sky paths against independently rotated comparison sectors."""

import sys
from cmclean import (
    pb,
    ab,
    pi,
    pos,
    ref,
    phase_clean,
    fetch,
    np,
    read,
    write,
    Path,
    base,
)
from cmscan import chord

bins = 16384
draws = 32768
ways = {1: "pro", -1: "retro", 0: "fixed"}
drifts = [0.0, -0.32, 0.32]


def source(name):
    return read(Path(name) if Path(name).exists() else base / name)


def weighted(z, sig):
    z = -np.clip(z / sig, -4, 4)
    return np.column_stack(
        [z / (sig.mean() / 1000), np.full(len(z), 1 / (sig.mean() / 1000) ** 2)]
    )


def shifts(t, z, sig, p, e, way):
    # Each two-minute sample covers a short interval of possible epochs for
    # each projected stellar disk. Difference arrays accumulate every phase.
    w = weighted(z, sig)
    out = np.zeros((3, bins))
    r = (t - e) / p
    ap = ab * (p / pb) ** (2 / 3)
    for x in pos(t) * way * ab if way else np.zeros((1, len(t))):
        l = (
            np.ceil((r - np.arcsin((x + chord) / ap) / (2 * pi)) * bins).astype(int)
            % bins
        )
        h = (
            np.ceil((r - np.arcsin((x - chord) / ap) / (2 * pi)) * bins).astype(int)
            % bins
        )
        for i, u in enumerate(w.T):
            diff = np.bincount(l, u, minlength=bins) - np.bincount(h, u, minlength=bins)
            out[i] += diff.cumsum() + u[l > h].sum()
    out[:, out[2] < 1.0e-6] = 0
    return out


def windows(t, p, e, way):
    a = ab * (p / pb) ** (2 / 3)
    x = 2 * pi * (t - e) / p
    for u in pos(t) * way * ab if way else np.zeros((1, len(t))):
        yield (np.cos(x) > 0) & (abs(a * np.sin(x) - u) < chord)


def stats(a, sign):
    b = a.sum(0)
    u = sign * b[:2] / np.sqrt(np.maximum(1.0e-8, b[2]))
    omit = sign * (b[:2] - a[:, :2]) / np.sqrt(np.maximum(1.0e-8, b[2] - a[:, 2:3]))
    leave = omit.min((0, 1))
    n = (a[:, 2] > 1.0).sum(0)
    stat = np.where(n >= 4, np.minimum(np.min(u, axis=0), leave + 1.4), -1.0e5)
    return stat, leave, u, n


def evaluate(a, r, drift, rotations=None):
    sign, way = int(r["sign"]), int(r["way"])
    p, e, d = [float(r[k]) for k in ["p", "e", "d"]]
    p *= 1 + drift * d / 1200
    series = []
    events = []
    for j, (sector, t, y, sig) in enumerate(a):
        weights = weighted(y, sig)
        direct = np.zeros(3)
        for k, mask in enumerate(windows(t, p, e, way)):
            direct += weights[mask].sum(0)
            cycles = np.rint((t - e) / p).astype(int)
            for c in np.unique(cycles[mask]):
                keep = (cycles == c) & mask
                events.append(
                    dict(
                        way=way,
                        rank=r["rank"],
                        sign=sign,
                        drift=drift,
                        sector=sector,
                        star=k + 1 if way else 0,
                        cycle=c,
                        first=t[keep].min(),
                        last=t[keep].max(),
                        n=keep.sum(),
                        pdc=-sign * y[keep, 0].mean(),
                        sap=-sign * y[keep, 1].mean(),
                    )
                )
        if rotations is not None:
            bank = shifts(t, y, sig, p, e, way)
            np.testing.assert_allclose(bank[:, 0], direct, atol=1.0e-6)
            series.append(bank[:, rotations[j]])
        else:
            series.append(direct[:, None])
    arr = np.stack(series)
    stat, leave, u, n = stats(arr, sign)
    pos = int((np.min(sign * arr[:, :2, 0], axis=1) > 0).sum())
    out = dict(
        way=way,
        sign=sign,
        rank=r["rank"],
        drift=drift,
        p=p,
        e=e,
        coarse=r["z"],
        score=stat[0],
        pdc=u[0, 0],
        sap=u[1, 0],
        omit=leave[0],
        sectors=n[0],
        positive=pos,
        cycles=len({v["cycle"] for v in events}),
        samples=sum(v["n"] for v in events),
    )
    return out, events, stat


def run(hold):
    if not hold:
        pred = sum([source("cmdra_phase_" + tag + ".csv") for tag in ways.values()], [])
        assert len(pred) == 72
        write("cmdra_predictions.csv", pred)
    else:
        pred = source("cmdra_predictions.csv")
    a = phase_clean(fetch("test" if hold else "search")[0])
    data = []
    detail = []
    rng = np.random.default_rng(199574208)
    shifts = (
        np.column_stack(
            [np.zeros(len(a), int), rng.integers(0, bins, size=(len(a), draws))]
        )
        if hold
        else None
    )
    maximum = np.full(draws, -1.0e6)
    for i, r in enumerate(pred):
        for drift in drifts if hold else [0.0]:
            out, events, s = evaluate(a, r, drift, shifts)
            if hold:
                maximum = np.maximum(maximum, s[1:])
                out["individual"] = sum(s[1:] >= s[0])
            data.append(out)
            detail += events
        if i % 12 == 0:
            print(i, r["way"], r["sign"], out["score"], flush=True)
    if hold:
        for r in data:
            ge = int((maximum >= r["score"]).sum())
            p = (1 + ge) / (draws + 1)
            ok = (
                r["score"] >= 4.5
                and r["omit"] >= 3.2
                and r["positive"] >= 0.65 * r["sectors"]
                and r["cycles"] >= 4
                and p <= 0.05
            )
            r.update(ge=ge, adjusted=p, passed=int(ok))
        write(
            "cmdra_maximum.csv",
            [dict(draw=j + 1, score=x) for j, x in enumerate(maximum)],
        )
    tag = "cmdra_held" if hold else "cmdra_train"
    write(tag + ".csv", data)
    write(tag + "_events.csv", detail)


if __name__ == "__main__":
    run("--test" in sys.argv)
