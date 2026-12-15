"""Report depths at all fixed times, no outlier clipping, with source-level control."""

import numpy as np
from beatlist import read, write


def analyze():
    table = {(v["star"], v["transit_id"]): v for v in read("dr4flux.csv")}
    visits = read("dr4times.csv")
    assert len(table) == len(visits)
    allrows = []
    for star in dict.fromkeys(x["star"] for x in visits):
        a = [
            dict(
                r,
                **{
                    k: v
                    for k, v in table[r["star"], r["transit_id"]].items()
                    if k not in r
                },
            )
            for r in visits
            if r["star"] == star
        ]
        field = lambda c: np.array([float(r[c]) for r in a])
        event = (
            (field("inside") > 0) | (field("percent0") > 0) | (field("percent1") > 0)
        )
        rows = [
            dict(
                star=star,
                transit_id=r["transit_id"],
                btjd=r["btjd"],
                dt=r["dt"],
                inside=r["inside"],
                core=r["core"],
                model0=r["percent0"],
                model1=r["percent1"],
                n=r["n"],
            )
            for r in a
        ]
        for band in ["g", "rp", "bp"]:
            flux, err = field(band + "_flux"), field(band + "_flux_error")
            good = np.isfinite(flux)
            ref = flux[~event & good]
            baseline = np.median(ref)
            mad = 1.4826 * np.median(np.abs(ref - baseline))
            for i, r in enumerate(rows):
                d = dict(
                    depth=100 * (1 - flux[i] / baseline),
                    error=100 * err[i] / baseline,
                    scatter=100 * mad / baseline,
                    rank=int((flux <= flux[i]).sum()) if good[i] else None,
                    total=int(good.sum()),
                )
                r.update({band + "_" + k: v for k, v in d.items()})
        for r in rows:
            if int(r["inside"]) or float(r["model0"]) > 0 or float(r["model1"]) > 0:
                print(
                    star,
                    "%6.2f" % float(r["dt"]),
                    r["n"],
                    "%7.2f ±%5.2f (mad %4.2f)"
                    % (r["g_depth"], r["g_error"], r["g_scatter"]),
                    r["g_rank"],
                    "/",
                    r["g_total"],
                    "red %6.1f ±%4.1f" % (r["rp_depth"], r["rp_error"]),
                )
        if star == "1438f":
            print(
                "deep central",
                sum(
                    r["g_depth"] >= 40 and r["g_rank"] * 10 <= r["g_total"]
                    for r in rows
                    if int(r["core"])
                ),
            )
        if star == "6257f":
            print(
                "deep visit",
                sum(
                    r["g_depth"] >= 10 and r["g_rank"] * 20 <= r["g_total"]
                    for r in rows
                    if int(r["inside"])
                ),
            )
        allrows.extend(rows)
    write("dr4result.csv", allrows)


if __name__ == "__main__":
    analyze()
