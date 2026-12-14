"""Conditional transit windows for follow-up observations at the bright star and neighbor."""

from clock1438 import Time, SkyCoord, get_body_barycentric, u, np, csv, write
from fold6257 import masks


def utc(bt):
    pos = SkyCoord(293.32347912, 76.92169774, unit="deg").cartesian.xyz.value
    t = Time(bt + 2457000, format="jd", scale="tdb")
    for _ in range(3):
        corr = (
            pos
            @ get_body_barycentric("earth", t).xyz.to_value(u.au)
            * 499.004784
            / 86400
        )
        t = Time(bt + 2457000 - corr, format="jd", scale="tdb")
    return t.utc.isot


def main():
    a = [
        r
        for r in csv.DictReader(open("model6257.csv"))
        if r["col"] == "0" and r["mode"] == "target" and r["group"] == "combined"
    ]
    assert len(a) > 100

    def col(name):
        return np.array([float(r[name]) for r in a])[:, None]

    n = np.arange(200, 270)
    mid = col("btjd80") + col("period") * (n - 80)
    d = col("duration") / 48
    lo, hi = np.percentile(mid[1:], [2.5, 97.5], axis=0)
    early = np.percentile((mid - d)[1:], 2.5, axis=0)
    late = np.percentile((mid + d)[1:], 97.5, axis=0)
    out = []
    for j, (t, b, c) in enumerate(zip(utc(mid[0]), utc(early), utc(late))):
        if not "2026-12-14" <= t < "2028-01-01":
            continue
        epoch = mid[0, j]
        gap = [24 * abs((epoch - e + p / 2) % p - p / 2) for p, e, h in masks]
        out.append(
            dict(
                cycle=n[j],
                bjd_tdb=round(epoch + 2457000, 7),
                center_utc=t[:16],
                early_ingress_utc=b[:16],
                late_egress_utc=c[:16],
                low_min=round((lo[j] - epoch) * 1440, 1),
                high_min=round((hi[j] - epoch) * 1440, 1),
                nearest_01_hours=round(gap[0], 2),
                nearest_02_hours=round(gap[1], 2),
                clear_8h=int(min(gap) > 8),
            )
        )
    write("calendar6257.csv", out)
    print(len(out), sum(r["clear_8h"] for r in out))
    print(next(v for v in out if v["clear_8h"]))


if __name__ == "__main__":
    main()
