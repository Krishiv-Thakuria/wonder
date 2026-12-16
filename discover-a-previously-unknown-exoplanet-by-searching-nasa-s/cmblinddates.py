"""Move the doublet winner by whole binary cycles and compare against both stars at once."""

from cmblindpairs import setup, inputs, direct, write, np
import csv
from pathlib import Path


def run():
    data, g = setup()
    with Path("cmblindpairs.csv").open() as f:
        r = next(csv.DictReader(f))
    assert r["selection"] == "all" and r["rank"] == "1" and r["sign"] == "1"
    e, p = [float(r[k]) for k in ("e", "p")]
    pb = g["pb"]
    out = []
    summary = []
    for (s, t, y, sd), v in zip(data, inputs(data, g)):
        used = int(s in [int(r["a_sector"]), int(r["b_sector"])])
        center = e + round((np.median(t) - e) / p) * p
        ls = []
        for shift in range(-30, 31):
            ref = center + shift * pb
            if not t[0] < ref < t[-1]:
                continue
            # One conjunction, whichever interval the trial date falls within.
            local = v[abs(t - ref) < 0.5 * pb]
            c = direct(local, g, p, ref)
            if min(c[:, 3]) < 3:
                continue
            if shift == 0:
                np.testing.assert_allclose(c, direct(v, g, p, e), atol=1e-8)
            a = c[:, :2] / np.sqrt(c[:, 2, None])
            ls.append(
                dict(
                    sector=s,
                    seed=used,
                    cycles=shift,
                    date=ref,
                    na=int(c[0, 3]),
                    nb=int(c[1, 3]),
                    a_corrected=a[0, 0],
                    a_raw=a[0, 1],
                    b_corrected=a[1, 0],
                    b_raw=a[1, 1],
                    weak=a.min(),
                    pooled=(c[:, :2].sum(0) / np.sqrt(c[:, 2].sum())).min(),
                )
            )
        truth = next(u for u in ls if u["cycles"] == 0)
        out.extend(ls)
        rank = sum(v["weak"] >= truth["weak"] for v in ls)
        pooled_rank = sum(v["pooled"] >= truth["pooled"] for v in ls)
        ok = sum(v["weak"] > 0 for v in ls)
        summary.append(
            dict(
                sector=s,
                seed=used,
                n=len(ls),
                positive=ok,
                at_zero=truth["weak"],
                rank=rank,
                pooled=truth["pooled"],
                prank=pooled_rank,
            )
        )
        print(
            s,
            used,
            len(ls),
            ok,
            round(truth["weak"], 2),
            rank,
            round(truth["pooled"], 2),
            pooled_rank,
        )
    write("cmblinddates.csv", out)
    write("cmblindrank.csv", summary)
    v = [q for q in summary if not q["seed"]]
    print(
        "descriptive joint all-positive rate",
        np.prod([r["positive"] / r["n"] for r in v]),
        "top weak, pooled",
        sum(q["rank"] == 1 for q in v),
        sum(q["prank"] == 1 for q in v),
    )


if __name__ == "__main__":
    run()
