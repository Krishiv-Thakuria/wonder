"""Test earlier pipeline clocks for overlap with the projected CM Dra crossings."""

import re
from cmwindow import np, source, p, write


def compare():
    a = source("cmcatalog.csv")
    b = source("cmwindow.csv")
    out = []
    for row in a:
        ix = re.search(r"-s([0-9]+)-s([0-9]+)_", row["source"])
        if not ix or not row["ep"]:
            continue
        lo, hi = map(int, ix.groups())
        per, epoch, width = map(float, [row["period"], row["ep"], row["hours"]])
        if not np.isfinite(per) or per <= 0:
            continue
        hits = []
        count = 0
        for event in b:
            if not lo <= int(event["sector"]) <= hi or event["sector"] == "15":
                continue
            t = float(event["center"])
            dx = abs((t - epoch + per / 2) % per - per / 2) * 1440
            count += 1
            if dx < (float(event["minutes"]) + 60 * width) * 0.5 + 8:
                hits.append(event["sector"] + "-" + event["star"])
        alias = min(abs(per / p / rat - 1) for rat in [0.25, 1 / 3, 0.5, 1, 2, 3, 4])
        out.append(
            dict(
                **row,
                n_windows=count,
                n_overlap=len(hits),
                hit=" ".join(hits),
                alias_gap=alias,
            )
        )
    write("cmoverlap.csv", out)
    for cut in [0, 5, 10]:
        cols = [r for r in out if r["n_windows"] >= cut]
        print(cut, len(cols), "match", sum(r["alias_gap"] < 0.01 for r in cols))
        if cols:
            print(
                "most overlaps",
                [
                    (r["tic"], r["period"], r["n_windows"], r["n_overlap"], r["hit"])
                    for r in sorted(cols, key=lambda x: -x["n_overlap"])[:3]
                ],
            )
    for r in out:
        if r["tic"] == "199574208" and float(r["period"]) > 10:
            print(r["period"], r["n_windows"], r["n_overlap"], r["hit"])


if __name__ == "__main__":
    compare()
