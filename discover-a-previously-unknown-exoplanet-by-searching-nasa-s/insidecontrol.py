"""Recover real inner planets using only the next planet to set the search band."""

from insidejudge import evaluate
from insidesearch import source, search, series, np, write, Path
from collections import defaultdict


def truth(r, t):
    p, e = [float(t[k]) for k in ["p", "t"]]
    width = float(t["dur"]) / 24.0
    phase = (r["e"] - e + p / 2) % p - p / 2
    drift = (r["p"] - p) * 1400 / p
    return abs(drift) < width and abs(phase) < 0.55 * width


def main():
    catalog = defaultdict(list)
    for v in source("turnmask.csv"):
        catalog[v["kic"]].append(v)
    files = defaultdict(list)
    for mode in ["train", "check"]:
        for v in source("turn" + mode + ".csv"):
            files[v["kic"]].append(v)
    output = []
    detail = []
    folder = Path("insideold")
    folder.mkdir(exist_ok=True)
    for k, c in catalog.items():
        rows = sorted(files[k], key=lambda r: int(r["q"]))
        target, second = c[:2]
        if len(rows) < 13 or not 0.48 < float(target["p"]) < min(
            16.0, 0.86 * float(second["p"])
        ):
            continue
        loc = folder / (k + ".csv")
        if not loc.is_file():
            # Process all quarters with only the neighboring planet masked.
            a = series([v for i, v in enumerate(rows) if i % 5 in (0, 2, 3)], second)
            check = series([v for i, v in enumerate(rows) if i % 5 == 1], second)
            confirm = series([v for i, v in enumerate(rows) if i % 5 == 4], second)
            forecasts = search(a, second)
            first, _ = evaluate(k, check, [], forecasts)
            previous = {(k, r["sign"], r["rank"]): r for r in first}
            result, _ = evaluate(k, check, confirm, forecasts, previous)
            items = []
            for r, w in zip(forecasts, result):
                items.append(
                    dict(
                        **w,
                        correct=int(truth(w, target)),
                        training=r["stat"],
                        z=r["z"],
                        wave=r["residual"],
                        harmonic=r["harmonic"],
                        original=target["p"],
                        name=target["name"],
                        depth_true=target["depth"],
                    )
                )
            write(loc, items)
        scored = source(str(loc))
        detail.extend(scored)
        candidates = [v for v in scored if int(v["correct"]) and int(v["sign"]) > 0]
        out = dict(
            kic=k,
            name=target["name"],
            depth=target["depth"],
            p=target["p"],
            outer=second["p"],
            found=int(bool(candidates)),
            eligible=sum(int(v["eligible"]) for v in candidates),
            passed=sum(int(v["passed"]) for v in candidates),
        )
        output.append(out)
        print(k, out["found"], out["eligible"], out["passed"], flush=True)
    print(
        "total",
        len(output),
        *[sum(r[k] for r in output) for k in ["found", "eligible", "passed"]],
    )
    write("insidecontrol.csv", output)
    write("insidecontroldetail.csv", detail)


if __name__ == "__main__":
    main()
