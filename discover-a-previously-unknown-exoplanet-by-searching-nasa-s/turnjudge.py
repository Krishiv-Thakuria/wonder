"""Test the timing, sign, duration and active quarters fixed in turnpred.csv."""

from turnsearch import fields, light, portion, np, source, write, sys, periods
from suncheck import bins, parts, summ, summarize, direct
from turnplant import summary

B = 131072
family = 53


def trained(r):
    return (
        float(r["stat"]) >= 4.25
        and float(r["z"]) >= 5.2
        and int(r["nq"]) >= 3
        and int(r["positive"]) >= 0.65 * int(r["nq"])
    )


def evaluate(k, forecasts, files):
    a = light(k, files)
    rand = np.random.default_rng([int(k), 382041])
    turns = {q: rand.integers(0, bins, B) for q, *_ in a}
    max_scores = np.full(B, -1.0e6)
    scores = []
    detail = []
    for r in forecasts:
        x = portion(a, r["mode"])
        tag = {f: r[f] for f in ["kic", "mode", "sign", "rank"]}
        good = trained(r)
        if x:
            m, qs = parts(x, r, int(r["sign"]))
            sign = int(r["sign"])
            direct(x, r, m * np.array([sign, sign, 1, 1, 1, 1])[None, :, None])
            est = summarize(m)
            for q, h in zip(qs, m):
                detail.append(
                    dict(
                        **tag,
                        q=q,
                        corrected=h[0, 0],
                        raw=h[1, 0],
                        info=h[2, 0],
                        num_pdc=h[3, 0],
                        num_sap=h[4, 0],
                        den=h[5, 0],
                    )
                )
            for i in range(0, B, 4096):
                v = np.array([h[:3, turns[q][i : i + 4096]] for q, h in zip(qs, m)])
                max_scores[i : i + 4096] = np.maximum(max_scores[i : i + 4096], summ(v))
        else:
            est = dict(
                stat=-1.0e6, corrected=0, raw=0, depth=0, sap=0, nq=0, positive=0
            )
        scores.append(
            dict(
                **tag,
                p=r["p"],
                e=r["e"],
                width=r["width"],
                training=r["stat"],
                eligible=int(good),
                **est,
            )
        )
    for row in scores:
        ge = int(np.sum(max_scores >= row["stat"]))
        adj = min(1.0, family * (ge + 1) / (B + 1))
        passed = (
            row["eligible"]
            and row["stat"] >= 4.25
            and row["nq"] >= 2
            and row["positive"] >= 0.65 * row["nq"]
            and adj <= 0.05
        )
        row.update(ge=ge, adjusted=adj, passed=int(passed))
    print(k, len(scores), sum(r["passed"] for r in scores), flush=True)
    return scores, detail


def run():
    keys = {r["kic"] for r in source("turnpred.csv")}
    splits = fields("train"), fields("check")
    assert keys == set(splits[0]) == set(splits[1])
    assert len(source("turnfields.csv")) == family
    assert not (
        {v["sha"] for v in source("turntrain.csv")}
        & {v["sha"] for v in source("turncheck.csv")}
    )
    scores = []
    points = []
    for k, files in splits[1].items():
        pred = [r for r in source("turnpred.csv") if r["kic"] == k]
        vals, detail = evaluate(k, pred, files)
        scores.extend(vals)
        points.extend(detail)
    write("turnheld.csv", scores)
    write("turnparts.csv", points)
    judge(True)


def judge(held):
    train = fields("train")
    targets = {r["kic"] for r in source("turnfields.csv")}
    assert len(targets) == family
    pred = source("turnpred.csv")
    assert {r["kic"] for r in pred} == set(train)
    for mode in ["train"] + (["check"] if held else []):
        data = source("turn" + mode + ".csv")
        rows = [
            r
            for r in source("turnindex.csv")
            if r["sample"] == mode and r["kic"] in train
        ]
        assert {r["name"] for r in rows} == {r["name"] for r in data} and len(
            rows
        ) == len(data)
        print(mode, len(data), sum(int(r["n"]) for r in data))
    print(len(train), len(pred))
    summary(source("turnplant.csv"))
    for mode in periods:
        x = [r for r in pred if r["mode"] == mode]
        print(
            mode,
            len(x),
            *[sum(trained(r) for r in x if int(r["sign"]) == s) for s in (1, -1)],
        )
    if held:
        scores = source("turnheld.csv")
        assert len(scores) == len(pred)
        for sign in (1, -1):
            rows = [r for r in scores if int(r["sign"]) == sign and int(r["eligible"])]
            print(sign, len(rows), sum(int(v["passed"]) for v in rows))
            for r in sorted(rows, key=lambda v: -float(v["stat"]))[:5]:
                print(r["kic"], r["mode"], r["p"], r["stat"], r["adjusted"])


if __name__ == "__main__":
    if "--measure" in sys.argv:
        run()
    else:
        judge("--held" in sys.argv)
