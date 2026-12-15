"""Evaluate preselected field stars on the same Gaia crossing, no clipping."""

from collections import defaultdict
import numpy as np
from beatlist import read, write


def row(tid):
    return (int(tid) >> 12) & 7


def fov(tid):
    return 1 + ((int(tid) >> 15) & 3)


def tick(tid):
    return ((int(tid) >> 17) & 0x000003FFFFFFFFFF) * 0.0002048


def compare():
    control = read("dr4controls.csv")
    data = defaultdict(list)
    for v in read("dr4fieldflux.csv"):
        data[v["source_id"]].append(v)
    observed = {x["transit_id"]: x for x in read("dr4result.csv")}
    outcomes = []
    for v in control:
        sid = v["id"]
        target = v["transit_id"]
        z = [
            a
            for a in data[sid]
            if np.isfinite(float(a["flux"])) and fov(a["transit_id"]) == fov(target)
        ]
        if not z:
            continue
        nearest = min(z, key=lambda r: abs(tick(r["transit_id"]) - tick(target)))
        dt = tick(nearest["transit_id"]) - tick(target)
        limit = 150
        if abs(dt) > limit:
            continue
        other = [
            a for a in data[sid] if abs(tick(a["transit_id"]) - tick(target)) > limit
        ]
        a = np.array([float(r["flux"]) for r in other])
        ref = np.nanmedian(a)
        assert np.isfinite(ref) and ref > 0
        scat = 148.26 * np.nanmedian(abs(a / ref - 1))
        loss = 100 * (1 - float(nearest["flux"]) / ref)
        outcomes.append(
            dict(
                star=v["star"],
                target=target,
                sid=sid,
                visit=nearest["transit_id"],
                dt=dt,
                seconds_tdb=(float(nearest["btjd"]) - float(v["btjd"])) * 86400,
                target_row=row(target),
                row=row(nearest["transit_id"]),
                G=v["G"],
                along=v["along"],
                across=v["across"],
                depth=loss,
                error=100 * float(nearest["err"]) / ref,
                scatter=scat,
                rank=int(np.nansum(a < float(nearest["flux"]))) + 1,
                total=int(np.isfinite(a).sum()) + 1,
            )
        )
    write("dr4neighbors.csv", outcomes)
    results = []
    for k in dict.fromkeys(q["target"] for q in outcomes):
        for restrict in [False, True]:
            sample = [
                r
                for r in outcomes
                if r["target"] == k and (not restrict or r["row"] == r["target_row"])
            ]
            if not sample:
                continue
            v = observed[k]
            d = float(v["g_depth"])
            depths = np.array([r["depth"] for r in sample])
            med = np.median(depths)
            mad = 1.4826 * np.median(abs(depths - med))
            result = dict(
                star=v["star"],
                target=k,
                same_row=int(restrict),
                n=len(sample),
                depth=d,
                reference=med,
                scatter=mad,
                adjusted=100 * (1 - (100 - d) / (100 - med)),
                faint_rank=1 + sum(depths > d),
            )
            results.append(result)
            print(
                v["star"],
                k[:6],
                int(restrict),
                len(sample),
                *(round(x, 3) for x in [d, med, mad, result["adjusted"]]),
                result["faint_rank"],
            )
    write("dr4fieldtest.csv", results)


if __name__ == "__main__":
    compare()
