"""Matched scan-angle comparisons for five Gaia visits of particular interest."""

from beatlist import read, write
import numpy as np


def test():
    theta = {
        r["transit_id"]: float(r["angle"])
        for r in read("dr4pixels.csv")
        if r["af"] == "5"
    }
    light = read("dr4result.csv")
    exclude = {r["transit_id"] for r in read("dr4ccdtest.csv") if int(r["event"])}
    out = []
    for event in read("dr4geometry.csv"):
        k = event["star"]
        tid = event["transit_id"]
        th = theta[tid]
        same = [
            v
            for v in light
            if v["star"] == k
            and v["transit_id"] not in exclude
            and np.isfinite(theta.get(v["transit_id"], np.nan))
        ]
        target = next(v for v in light if v["transit_id"] == tid)
        for wrap in [180, 360]:

            def dist(r):
                return abs((theta[r["transit_id"]] - th + wrap / 2) % wrap - wrap / 2)

            s = sorted(same, key=dist)
            for n in [5, 10, 20]:
                ref = s[:n]
                base = 1 - np.array([float(v["g_depth"]) for v in ref]) / 100
                loss = 100 * (
                    1 - (1 - float(target["g_depth"]) / 100) / np.median(base)
                )
                sigma = 148.26 * np.median(abs(base / np.median(base) - 1))
                rank = 1 + sum(
                    float(v["g_depth"]) > float(target["g_depth"]) for v in ref
                )
                row = dict(
                    **event,
                    wrap=wrap,
                    n=n,
                    span=dist(ref[-1]),
                    loss=loss,
                    scatter=sigma,
                    rank=rank,
                )
                out.append(row)
                if n == 10:
                    print(
                        k,
                        tid[:6],
                        wrap,
                        "span, loss, scatter",
                        *(round(row[z], 2) for z in ["span", "loss", "scatter"]),
                        rank,
                    )
    write("dr4rotate.csv", out)


if __name__ == "__main__":
    test()
