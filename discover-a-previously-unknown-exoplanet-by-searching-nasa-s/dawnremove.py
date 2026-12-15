"""Check whether any passing control prediction survives hiding the known event windows."""

from fractions import Fraction

from dawnload import source
from suncheck import parts, summarize
from sunrise import manifests, np, series, stars, write


def run():
    fields = manifests()
    masks = stars()
    periods = {v["kic"]: float(v["known"]) for v in source("dawncontrols.csv")}
    table = source("dawncontroltest.csv")
    out = []
    for k, p in periods.items():
        a = series(fields[k][1::3], masks[k])
        for r in table:
            if r["kic"] != k or not int(r["passed"]):
                continue
            sign = int(r["sign"])
            signal = summarize(parts(a, r, sign)[0])
            ratio = p / float(r["p"])
            f = Fraction(ratio).limit_denominator(4)
            out.append(
                {
                    "kic": k,
                    "sign": sign,
                    "rank": r["rank"],
                    "period": r["p"],
                    "known": p,
                    "ratio": str(f),
                    "fractional": ratio / float(f) - 1,
                    "before": r["stat"],
                    "after": signal["stat"],
                    "before_ppm": r["depth"],
                    "after_ppm": signal["depth"],
                }
            )
    print(
        len(out),
        "passing trials",
        sum(r["sign"] == 1 and r["rank"] == "1" for r in out),
        "known periods",
    )
    print("max departure", max(abs(r["fractional"]) for r in out))
    print(
        "after masking",
        np.round(np.percentile([r["after"] for r in out], [0, 50, 100]), 3),
    )
    write("dawnremove.csv", out)


if __name__ == "__main__":
    run()
