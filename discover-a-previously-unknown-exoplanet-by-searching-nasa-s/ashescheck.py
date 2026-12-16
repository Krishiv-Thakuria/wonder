"""Check all saved short moving-star predictions in the reserved sector of J2102-4145."""

from ashes import (
    np,
    clean,
    read,
    readobs,
    write,
    values,
    model,
    inputs,
    measure,
    direct,
)
from doublettest import folded, B


def compare(data, items, span):
    a = inputs(data, model)[0]
    reference = np.full(B, -1000.0)
    rows = []
    for r in items:
        p, e, w, sign = float(r["p"]), float(r["e"]), float(r["width"]), int(r["sign"])
        half = 0.6 * w * p / span
        cycles = np.max(abs(a[[0, -1], 0] - e)) / p + 1
        m = int(np.ceil(half * cycles / (0.2 * w)))
        ps = p + np.linspace(-half, half, 2 * m + 1)
        best = np.full(B, -1000.0)
        hist = []
        for i, u in enumerate(ps):
            x = folded(a, model, u, e)
            z, both, weak = values(x[:, None, :, :], sign)
            best = np.maximum(best, z)
            hist.append((z[0], i, both[0], weak[0], x[0]))
        reference = np.maximum(reference, best)
        score, k, both, weak, truth = max(hist, key=lambda r: r[0])
        expected = measure(data, model, np.array([[ps[k], e]]))[0, 0]
        np.testing.assert_allclose(expected, truth, atol=1.0e-7, rtol=1.0e-7)
        np.testing.assert_allclose(
            direct(a, model, ps[k], e), truth, atol=1e-7, rtol=1e-7
        )
        rows.append(
            dict(
                sign=sign,
                rank=r["rank"],
                p=p,
                e=e,
                train=r["score"],
                trials=len(ps),
                half_sec=half * 86400,
                nominal=hist[m][0],
                test=score,
                both=both,
                weak=weak,
                shift_sec=(ps[k] - p) * 86400,
                na=int(truth[0, 3]),
                nb=int(truth[1, 3]),
                individual=sum(best >= score) / B,
            )
        )
        print(sign, r["rank"], round(score, 3), flush=True)
    for r in rows:
        tail = sum(reference >= r["test"]) / B
        r.update(
            tail=tail,
            passed=int(tail <= 0.01 and float(r["train"]) >= 4.0 and r["test"] >= 4.5),
        )
    return rows, reference


def run():
    items = read("ashesforecast.csv")
    assert len(items) == 32
    meta = read("ashes105.csv")[0]
    t, y, r = readobs(95)
    assert r["sha"] != meta["sha"]
    a, sd = clean(95, t, y)
    write("ashes95.csv", [dict(**r, raw=sd[0], pdc=sd[1], use=len(a[0][1]))])
    out, z = compare(a, items, float(meta["hi"]) - float(meta["lo"]))
    write("ashesheld.csv", out)
    ix = np.argsort(-z)[:200]
    write("ashesmax.csv", [dict(phase=j / B, score=z[j]) for j in ix])
    print("passes", sum(r["passed"] for r in out), "max", np.max(z), flush=True)


if __name__ == "__main__":
    run()
