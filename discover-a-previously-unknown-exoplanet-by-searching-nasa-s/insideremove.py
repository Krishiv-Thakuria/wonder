"""Repeat the control evaluation with the catalog signal and all others masked."""

from insidejudge import evaluate
from insidesearch import source, write, defaultdict, score, remove
from turnsearch import light
from suncheck import parts, summarize


def main():
    fields = defaultdict(list)
    trials = defaultdict(list)
    for m in ["turntrain.csv", "turncheck.csv"]:
        for v in source(m):
            fields[v["kic"]].append(v)
    for r in source("insidecontroldetail.csv"):
        trials[r["kic"]].append(r)
    out = []
    for k, forecast in trials.items():
        if not any(int(r["passed"]) for r in forecast):
            continue
        ordered = sorted(fields[k], key=lambda a: int(a["q"]))

        def get(which):
            return light(k, [v for i, v in enumerate(ordered) if i % 5 in which])

        train = get([0, 2, 3])
        check = get([1])
        confirm = get([4])
        for r in forecast:
            r.update(summarize(parts(train, r, int(r["sign"]))[0]))
            r.update(residual=score(remove(train, r, int(r["harmonic"])), r))
        first, _ = evaluate(k, check, [], forecast)
        previous = {(k, r["sign"], r["rank"]): r for r in first}
        results, _ = evaluate(k, check, confirm, forecast, previous)
        for r, v in zip(forecast, results):
            if not int(r["passed"]):
                continue
            out.append(
                dict(
                    **v,
                    training=r["stat"],
                    original=r["original"],
                    match=r["correct"],
                    before=r["combined"],
                )
            )
        print(k, len(out), sum(r["passed"] for r in out), flush=True)
    write("insideremove.csv", out)
    for s, y in [("1", "1"), ("1", "0"), ("-1", "0")]:
        a = [r for r in out if r["sign"] == s and r["match"] == y]
        print(
            s,
            y,
            len(a),
            sum(r["eligible"] for r in a),
            sum(r["passed"] for r in a),
            max(float(r["combined"]) for r in a),
        )


if __name__ == "__main__":
    main()
