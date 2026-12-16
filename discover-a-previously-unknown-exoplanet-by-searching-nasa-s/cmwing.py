"""Fixed check for an extra crossing adjacent to a primary stellar eclipse."""

from cmjointcheck import np, source, write, ep, pb, e, p, load, profile
from cmshape import loss


def run():
    row = next(
        r for r in source("cmjointbest.csv") if r["key"] == "sap" and r["ref"] == "6"
    )
    name = next(v["name"] for v in source("cmdra_files.csv") if v["sector"] == "26")
    t, y = load(name)
    mid = ep + round((e - 11 * p - ep) / pb) * pb
    out = []
    points = []
    for k in range(-24, 25):
        dx = (t - mid - k * pb) * 1440
        ok = (abs(dx) >= 43) & (abs(dx) <= 115)
        x = dx[ok]
        inside = (x >= 43) & (x <= 56)
        off = (x < 0) | (x >= 66)
        if sum(inside) < 5 or sum(x < 0) < 20 or sum(x >= 66) < 15:
            continue
        a = np.column_stack([np.ones(len(x)), x / 100])
        m = profile(t[ok] - k * pb, 2.0, row)
        vals = []
        record = dict(
            shift=k, center=mid + k * pb, n=sum(inside), predicted=m[inside].mean()
        )
        for j, key in [(1, "sap"), (0, "pdc")]:
            z = y[ok, j]
            good = off.copy()
            for _ in range(4):
                b = np.linalg.lstsq(a[good], z[good], rcond=None)[0]
                res = z - a @ b
                good = off & (abs(res) < 5500)
            d = res[inside]
            gain = (loss(d / 1200) - loss((d + m[inside]) / 1200)).sum()
            vals.append(gain)
            record[key + "_gain"] = gain
            record[key + "_drop"] = -d.mean()
            for i in range(len(x)):
                points.append(
                    dict(
                        shift=k,
                        key=key,
                        minute=x[i],
                        resid=res[i],
                        model=-m[i],
                        used=int(inside[i]),
                    )
                )
        record["score"] = min(vals)
        out.append(record)
    out.sort(key=lambda r: -r["score"])
    write("cmwing.csv", out)
    write("cmwing_points.csv", points)
    for i, r in enumerate(out, 1):
        if r["shift"] == 0:
            print(i, len(out), r, flush=True)
            print(
                "pass",
                len(out) >= 12
                and i <= 2
                and r["score"] > 0
                and min(r["sap_drop"], r["pdc_drop"]) > 0,
            )
            return
    print("insufficient coverage")


if __name__ == "__main__":
    run()
