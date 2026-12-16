"""Recover the next catalog transit outside previously studied Kepler inner planets."""

from rimscan import series, source, write, search, Path
from rimselect import catalog, geometry
from rimjudge import judge
from insidecontrol import truth
from collections import defaultdict


def candidates():
    bank = catalog()
    files = defaultdict(list)
    for j in range(1, 6):
        for tag in ["train", "check"]:
            for r in source(f"dawn{j:02d}_{tag}.csv"):
                files[r["kic"]].append(r)
    for x in source("dawnplan.csv"):
        k = x["kic"]
        planets = sorted(bank[k], key=lambda r: r["p"])
        a, b = planets[:2]
        if not (
            0.46 < a["p"] <= 5
            and 1.2 < b["p"] / a["p"] < 5
            and b["p"] < 18
            and a["rho"] > 0.4
            and b["dur"] > 0
            and a["depth"] > 0
            and a["dur"] > 0
        ):
            continue
        g = geometry(a)
        if not 0.85 < g["ratio"] < 1.13:
            continue
        visits = sorted(files[k], key=lambda r: int(r["q"]))
        if len(visits) < 13:
            continue
        yield k, dict(**a, **g), planets[1:], visits


def run():
    path = Path("rimpositive")
    path.mkdir(exist_ok=True)
    detail = []
    stars = []
    for k, star, others, rows in candidates():
        f = path / (k + ".csv")
        if not f.exists():
            a, b, c = [
                series([x for j, x in enumerate(rows) if j % 5 in indices], star)
                for indices in [(0, 2, 3), (1,), (4,)]
            ]
            if len(a) < 5:
                continue
            forecasts = search(a, star)
            output, _ = judge(k, b, c, forecasts)
            cases = []
            for r, q in zip(output, forecasts):
                matches = [v["koi"] for v in others if v["dur"] > 0 and truth(r, v)]
                cases.append(
                    dict(
                        **r,
                        match="|".join(matches),
                        seed=q["z"],
                        train=q["stat"],
                        residual_train=q["residual"],
                    )
                )
            write(str(f), cases)
        data = source(str(f))
        detail += data
        next_planet = others[0]
        correct = [
            r
            for r in data
            if int(r["sign"]) == 1 and next_planet["koi"] in r["match"].split("|")
        ]
        passed = [r for r in data if int(r["passed"])]
        stars.append(
            dict(
                kic=k,
                inner=star["p"],
                inner_ratio=star["ratio"],
                inner_b=star["b"],
                next=next_planet["p"],
                name=next_planet["name"],
                depth=next_planet["depth"],
                n=len(rows),
                found=int(bool(correct)),
                eligible=int(any(int(r["eligible"]) for r in correct)),
                passed=int(any(int(r["passed"]) for r in correct)),
                other=sum(int(r["sign"]) > 0 and not r["match"] for r in passed),
                bright=sum(int(r["sign"]) < 0 for r in passed),
            )
        )
        print(k, len(stars), stars[-1]["found"], stars[-1]["passed"], flush=True)
    write("rimcontrol.csv", stars)
    write("rimdetail.csv", detail)


if __name__ == "__main__":
    run()
