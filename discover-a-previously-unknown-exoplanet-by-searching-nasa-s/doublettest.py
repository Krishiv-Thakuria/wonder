"""Test the paired predictions against phase shifts in the reserved visits."""

from doubletscore import (
    measure,
    inputs,
    direct,
    evaluate,
    prepare,
    np,
    tau,
    write,
    Path,
)
from doubletseed import read, systems, clocks, fetch
import sys

B = 65536
draws = 65536


def folded(a, g, p, e):
    # Trial centers e+jP/B within the two stellar phase intervals.
    r = (p / g["pb"]) ** (2 / 3)
    w = np.c_[a[:, 3:], np.ones(len(a))]
    q = (a[:, 0] - e) / p
    result = []
    for k, dr in enumerate((g["da"], g["db"])):
        x = a[:, 1 + k]
        lo = np.floor((q - np.arcsin((x + dr) / r) / tau) * B).astype(int) + 1
        hi = np.ceil((q - np.arcsin((x - dr) / r) / tau) * B).astype(int)
        lo %= B
        hi %= B
        d = np.array(
            [
                (
                    np.bincount(lo, u, minlength=B) - np.bincount(hi, u, minlength=B)
                ).cumsum()
                + sum(u[lo > hi])
                for u in w.T
            ]
        ).T
        d[d[:, 3] < 0.5] = 0
        d[:, 3] = np.rint(d[:, 3])
        result.append(d)
    return np.stack(result, axis=1)


def judge(data, g, candidates):
    a = inputs(data, g)
    rng = np.random.default_rng([int(g["tic"]), 3373551])
    rolls = rng.integers(0, B, (len(data), draws + 1))
    rolls[:, 0] = 0
    best = np.full(draws, -1000.0)
    memo = []
    for r in candidates:
        p, e, sign = float(r["p"]), float(r["e"]), int(r["sign"])
        m = np.stack([folded(v, g, p, e)[j] for v, j in zip(a, rolls)], axis=1)
        raw = measure(data, g, np.array([[p, e]]))[0]
        np.testing.assert_allclose(m[0], raw, atol=1e-7, rtol=1e-7)
        for y, x in zip(a, m[0]):
            np.testing.assert_allclose(direct(y, g, p, e), x, atol=1e-7, rtol=1e-7)
        z, both, weak = evaluate(m, sign, False)
        best = np.maximum(best, z[1:])
        sizes = raw[:, :, 3].sum(0)
        memo.append(
            dict(
                tic=g["tic"],
                sign=sign,
                rank=r["rank"],
                p=p,
                e=e,
                train=r["score"],
                score=z[0],
                both=both[0],
                weak=weak[0],
                nA=int(sizes[0]),
                nB=int(sizes[1]),
                sectors=int((raw[:, :, 3].sum(1) > 0).sum()),
                single=int(sum(z[1:] >= z[0])),
            )
        )
    for v in memo:
        k = int(sum(best >= v["score"]))
        prob = min(1.0, 43 * (k + 1) / (draws + 1))
        v.update(
            max_exceed=k,
            adjusted=prob,
            passed=int(float(v["train"]) >= 4.5 and v["score"] >= 4.5 and prob <= 0.05),
        )
    return memo, best


def run():
    table = read(Path("doublettest.csv"))
    train = read(Path("doublettrain.csv"))
    pred = read(Path("doubletpred.csv"))
    assert set(v["name"] for v in table).isdisjoint(v["name"] for v in train)
    assert set(v["sha"] for v in table if v["sha"]).isdisjoint(v["sha"] for v in train)
    prm = clocks()
    out = []
    top = []
    status = []
    for r in systems():
        k = r["tic"]
        obs = fetch(r, "test", table)
        assert obs is not None
        forecast = [t for t in pred if t["tic"] == k]
        if not forecast:
            continue
        data = prepare(obs, prm[k])
        high = sum(float(t["score"]) >= 4.5 for t in forecast)
        status.append(
            dict(
                tic=k,
                n=len(obs),
                usable=len(data),
                points=sum(len(t) for s, t, y, sd in data),
                pred=len(forecast),
                high=high,
            )
        )
        if data:
            memo, best = judge(data, prm[k], forecast)
            out.extend(memo)
            for j, z in enumerate(np.sort(best)[::-1][:100]):
                top.append(dict(tic=k, rank=j + 1, score=z))
            print(
                k,
                len(data),
                len(memo),
                high,
                max(
                    (round(v["score"], 2) for v in memo if float(v["train"]) >= 4.5),
                    default="no",
                ),
                sum(v["passed"] for v in memo),
                flush=True,
            )
    write("doubletcheck.csv", status)
    if out:
        write("doubletheld.csv", out)
        write("doubletmax.csv", top)


if __name__ == "__main__":
    run()
