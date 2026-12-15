"""Reconstruct long-period clocks from integer seed spacings and compare with controls."""

from skipcycles import day, origin, read, write, base, catalog, np
from pathlib import Path


def classify(r, host):
    p, t, d = map(float, (r["period"], r["epoch"], r["width"]))
    best = None
    for v, e, w in catalog(host):
        if not 25 <= v <= 300:
            continue
        # Extrapolate the nearest predicted times at three separated epochs.
        x = t + np.rint((np.array([1400.0, 2700.0, 4000.0]) - t) / p) * p
        err = max(abs((x - e + v / 2) % v - v / 2))
        ok = abs(p / v - 1) < 0.001 and err < (d + w / 24) * 0.5
        z = (not ok, abs(p / v - 1), v, err)
        if best is None or z < best:
            best = z
    return best


def verify(rows):
    for r in rows:
        l, h, n = map(int, (r["first"], r["last"], r["steps"]))
        assert float(r["epoch"]) == origin + l / day
        assert float(r["period"]) == (h - l) / n / day
        assert 25 <= float(r["period"]) <= 300 and int(r["both"]) >= 3
        assert int(r["sign"]) in (-1, 1)
    assert len(set((r["tic"], r["sign"], r["rank"]) for r in rows)) == len(rows)


def report():
    hosts = {v["tic"]: v for v in read(base / "sample109.csv")}
    controls = read("skipcontrols.csv")
    verify(controls)
    out = []
    for r in controls:
        miss, frac, p, err = classify(r, hosts[r["tic"]])
        out.append(
            dict(
                **r,
                catalog_period=p,
                frac=frac,
                max_hours=err * 24,
                match=int(not miss),
            )
        )
    write("skipmatch.csv", out)
    for sign in ["1", "-1"]:
        valid = [r for r in out if r["sign"] == sign and r["rank"] == "1"]
        print(sign, len(valid), sum(v["match"] for v in valid))
        print(
            [
                (r["toi"], round(float(r["period"]), 4), round(r["max_hours"], 2))
                for r in valid
                if r["match"]
            ]
        )
        print(
            "unmatched",
            [
                (r["toi"], round(float(r["period"]), 3), round(r["catalog_period"], 3))
                for r in valid
                if not r["match"]
            ],
        )
    for file in ("skipcontrols_counts.csv", "skiptrain_counts.csv"):
        if Path(file).is_file():
            print(file, sum(int(v["n"]) for v in read(file)))
    if Path("skiptrain.csv").is_file():
        a = read("skiptrain.csv")
        verify(a)
        print(len(a), "predictions")
        for sign in ["1", "-1"]:
            s = [v for v in a if v["sign"] == sign and v["rank"] == "1"]
            print(
                sign,
                len(s),
                [
                    (r["toi"], round(float(r["period"]), 4), round(float(r["omit"]), 2))
                    for r in sorted(s, key=lambda v: -float(v["omit"]))[:5]
                ],
            )


if __name__ == "__main__":
    report()
