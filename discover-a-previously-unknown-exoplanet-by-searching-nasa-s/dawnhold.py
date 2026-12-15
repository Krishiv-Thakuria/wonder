"""Test the locked predictions without fitting any parameter on the reserved quarters."""

from dawnload import np, source, sys, write
from suncheck import bins, parts, summ, summarize
from sunrise import series

draws = 131072
family = 317


def score(k, pred, a):
    rng = np.random.default_rng(int(k) + 149213)
    shifts = {q: rng.integers(0, bins, draws) for q, *_ in a}
    maximum = np.full(draws, -1e6)
    results = []
    details = []
    for r in pred:
        bank, qs = parts(a, r, int(r["sign"]))
        measured = summarize(bank)
        # Keep the same phase rotation within each quarter across all trials.
        scores = np.empty(draws)
        for j in range(0, draws, 8192):
            u = np.array([v[:3, shifts[q][j : j + 8192]] for q, v in zip(qs, bank)])
            scores[j : j + 8192] = summ(u)
        maximum = np.maximum(scores, maximum)
        tag = {"kic": k, "rank": r["rank"], "sign": r["sign"]}
        results.append(
            dict(
                **tag,
                p=r["p"],
                e=r["e"],
                width=r["width"],
                fourier=r["z"],
                training=r["stat"],
                individual=int((scores >= measured["stat"]).sum()),
                **measured,
            )
        )
        for q, v in zip(qs, bank):
            details.append(
                dict(
                    **tag,
                    q=q,
                    c=v[0, 0],
                    r=v[1, 0],
                    info=v[2, 0],
                    pdc_num=v[3, 0],
                    sap_num=v[4, 0],
                    weight=v[5, 0],
                )
            )
    for v in results:
        ge = int(np.sum(maximum >= v["stat"]))
        adj = min(1.0, (ge + 1) * family / (draws + 1))
        ok = (
            adj <= 0.05
            and float(v["fourier"]) >= 5.5
            and float(v["training"]) >= 4
            and v["stat"] >= 4
            and v["nq"] >= 2
            and v["positive"] >= 0.75 * v["nq"]
        )
        v.update(ge=ge, adjusted=adj, passed=int(ok))
    return results, details


def compare(group):
    stem = f"dawn{group:02}_"
    data = source(stem + "check.csv")
    mask = source("dawnmasks.csv")
    pred = source(stem + "pred.csv")
    fields = source(stem + "fields.csv")
    train = source(stem + "train.csv")
    assert len(source("dawnplan.csv")) == family
    assert not {r["sha"] for r in data} & {r["sha"] for r in train}
    assert all(r["sample"] == "check" for r in data)
    assert (
        {r["kic"] for r in fields}
        == {r["kic"] for r in data}
        == {r["kic"] for r in pred}
    )
    results = []
    details = []
    for field in fields:
        k = field["kic"]
        obs = [v for v in data if v["kic"] == k]
        assert len(obs) == int(field["check"])
        a = series(obs, [r for r in mask if r["kic"] == k])
        scores, contrib = score(k, [r for r in pred if r["kic"] == k], a)
        results += scores
        details += contrib
        print(
            k,
            len(scores),
            round(max(r["stat"] for r in scores), 2),
            sum(r["passed"] for r in scores),
            flush=True,
        )
    assert len(pred) == len(results)
    write(stem + "out.csv", results)
    write(stem + "quarter.csv", details)


def controls_test():
    from dawnfit import refine
    from sunrise import blind, controls, manifests, stars

    out = []
    for v in controls():
        k = v["kic"]
        files = manifests()[k]
        m = [u for u in stars()[k] if u != v]
        a = series([r for i, r in enumerate(files) if i % 3 != 1], m)
        b = series(files[1::3], m)
        pred = []
        for q in blind(a, float(v["rho"])):
            if q["rank"] > 4:
                continue
            q.update(summarize(parts(a, q, int(q["sign"]))[0]))
            pred.append(refine(a, q))
        scores, _ = score(k, pred, b)
        print(
            k,
            v["name"],
            round(scores[0]["stat"], 2),
            round(scores[0]["adjusted"], 4),
            scores[0]["passed"],
            sum(r["passed"] for r in scores),
            flush=True,
        )
        out.extend(scores)
    write("dawncontroltest.csv", out)


if __name__ == "__main__":
    if sys.argv[1] == "control":
        controls_test()
    else:
        compare(int(sys.argv[1]))
