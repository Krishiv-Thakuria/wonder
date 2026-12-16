"""Rescore frozen circumbinary transit predictions on the separate visits."""

from pairscan import raw, systems, model, prepare, compare, write, rows, np, sys, Path
from twinjudge import draws, B
import hashlib


def ident(r):
    return tuple(str(r[k]) for k in ["tic", "kind", "way", "sign", "rank"])


def passes(v, t):
    return (
        int(v["ge"]) <= 9
        and float(v["score"]) >= 4.5
        and int(v["cycles"]) >= 2
        and int(v["positive"]) >= 0.65 * int(v["sectors"])
        and float(t["score"]) >= 3.0
        and int(t["cycles"]) >= 2
    )


def param(b):
    stars = {
        v["tic"]: {k: float(val) if k != "tic" else val for k, val in v.items()}
        for v in rows(f"pairstar{b}.csv")
    }
    forecasts = rows(f"pairpred{b}.csv")
    old = {ident(r): r for r in rows(f"pairscore{b}.csv")}
    assert len(old) == len(forecasts) == 80 * len(stars)
    for r in forecasts:
        t = old[ident(r)]
        assert t["e"] == r["e"] and t["p"] == r["p"]
    return stars, forecasts, old


def run(b):
    stars, forecasts, old = param(b)
    out = []
    details = []
    top = []
    visits = []
    assert draws == 32768 and 10 / (1 + draws) <= 0.05 / 150 < 11 / (1 + draws)
    for v in systems(b):
        tic = v["tic"]
        if tic not in stars:
            continue
        g = stars[tic]
        data, info = prepare(v, g, raw(v, "test"))
        visits.extend(info)
        # Keep shifts fixed across all forecasts for one star and visit.
        rng = np.random.default_rng([20261215, int(tic)])
        rolls = np.column_stack(
            [np.zeros(len(data), int), rng.integers(0, B, size=(len(data), draws))]
        )
        best = np.full(draws, -1000.0)
        block = []
        for r in forecasts:
            if r["tic"] != tic:
                continue
            if data:
                est, events, z = compare(data, model(g, r["kind"]), r, rolls)
                best = np.maximum(best, z[1:])
                hit = int((z[1:] >= z[0]).sum())
                if z[0] >= 3.5 and float(old[ident(r)]["score"]) >= 3:
                    details.extend(dict(kind=r["kind"], **event) for event in events)
            else:
                est = {k: r[k] for k in ("tic", "way", "sign", "rank", "p", "e")}
                est.update(
                    coarse=r["z"],
                    score=-1000,
                    pdc=0,
                    sap=0,
                    omit=0,
                    weakest=0,
                    sectors=0,
                    positive=0,
                    cycles=0,
                    samples=0,
                )
                hit = draws
            block.append(dict(kind=r["kind"], **est, single=hit))
        assert len(block) == 80 and np.isfinite(best).all()
        strongest = np.sort(best)[::-1][:64]
        for i, z in enumerate(strongest):
            top.append(dict(tic=tic, rank=i + 1, maximum=z))
        for a in block:
            ge = int((best >= a["score"]).sum())
            t = old[ident(a)]
            a.update(
                training=t["score"],
                ge=ge,
                tail=(1 + ge) / (1 + draws),
                adjusted=min(1, 150 * (1 + ge) / (1 + draws)),
            )
            a["passed"] = int(passes(a, t))
        out.extend(block)
        print(
            tic,
            len(data),
            *[
                round(max(r["score"] for r in block if int(r["sign"]) == j), 3)
                for j in (1, -1)
            ],
            round(strongest[9], 3),
            sum(a["passed"] for a in block),
            flush=True,
        )
    write(f"pairheld{b}.csv", out)
    write(f"pairmax{b}.csv", top)
    if visits:
        write(f"paircheck{b}.csv", visits)
    if details:
        write(f"pairevents{b}.csv", details)


def review(b, hold):
    stars, pred, old = param(b)
    targets = list(systems(b))
    assert set(stars) == {
        v["tic"] for v in rows(f"pairflag{b}.csv") if v["status"] == "ok"
    }
    train = {n for v in targets for n in v["train"].split()}
    test = {n for v in targets for n in v["test"].split()}
    assert not train & test
    for phase, keys in [("train", train), ("test", test)]:
        if not hold and phase == "test":
            break
        a = rows(f"pair{phase}{b}.csv")
        assert len(a) == len(keys) and keys == {r["name"] for r in a}
        print(phase, len(keys), sum(int(r["n"]) for r in a))
    print(
        "stars",
        len(stars),
        "of",
        len(targets),
        "predictions",
        len(pred),
        "reserved",
        len(test),
    )
    scores = rows(f"pairheld{b}.csv") if hold else list(old.values())
    if hold:
        maxima = rows(f"pairmax{b}.csv")
        assert len(maxima) == len(stars) * 64
        assert [ident(v) for v in scores] == [ident(v) for v in pred]
        for a in scores:
            t = old[ident(a)]
            vals = [float(v["maximum"]) for v in maxima if v["tic"] == a["tic"]]
            assert len(vals) == 64
            ge = sum(z >= float(a["score"]) for z in vals)
            assert min(64, int(a["ge"])) == ge
            assert (
                float(a["training"]) == float(t["score"])
                and t["p"] == a["p"]
                and t["e"] == a["e"]
            )
            assert int(a["passed"]) == passes(a, t)
            assert float(a["tail"]) == (1 + int(a["ge"])) / (draws + 1)
    for sign in ["1", "-1"]:
        cross = [
            v
            for v in scores
            if v["sign"] == sign
            and float(old[ident(v)]["score"]) >= 3.0
            and int(old[ident(v)]["cycles"]) >= 2
        ]
        print(sign, len(cross), sum(int(v.get("passed", 0)) for v in cross))
        if hold and cross:
            for v in sorted(
                cross, key=lambda r: (float(r["tail"]), -float(r["score"]))
            )[:2]:
                print(
                    v["tic"],
                    v["kind"],
                    v["p"],
                    round(float(v["score"]), 2),
                    v["adjusted"],
                )


if __name__ == "__main__":
    b = int(sys.argv[1])
    if "--measure" in sys.argv:
        run(b)
    review(b, "--held" in sys.argv or "--measure" in sys.argv)
