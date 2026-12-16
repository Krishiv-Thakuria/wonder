"""Check the earlier TEP transit-like features against the existing 17 paths."""

from cmnext import Time, get_body_barycentric, c, SkyCoord, u, fits, depth, np, write

# Event times relative to 2400000 and durations in days, Deeg et al. (1998)
# https://arxiv.org/pdf/astro-ph/9806371#page=10 , Table 5 and Figure 6.
dates = [
    (49485.395, 0.046),
    (49505.775, 0.05),
    (49505.785, 0.05),
    (49603.330, 0.033),
    (49603.399, 0.060),
    (49855.620, 0.098),
    (49909.535, 0.16),
]


def run():
    t, d = np.array(dates).T
    times = Time(2400000 + t, format="jd", scale="utc").tdb
    unit = SkyCoord(248.585, 57.163, unit="deg").cartesian.xyz.value
    correction = (unit @ get_body_barycentric("sun", times).xyz / c).to_value(u.day)
    centers = times.jd - 2457000 + correction
    # Look over a four-day interval around each event. Censor longer misses.
    x = np.arange(-2880, 2881, 2.0)
    grid = (centers[:, None] + x / 1440).flatten()
    result = []
    for label, row in fits():
        coarse = depth(grid, row, 0.025).sum(0).reshape(len(centers), -1)
        fine = depth(grid, row, 0.0125).sum(0).reshape(len(centers), -1)
        for j, (t0, h) in enumerate(dates):
            inside = abs(x) <= h * 720 + 2
            q = fine[j] > 100
            near = x[q][np.argmin(abs(x[q]))] if q.any() else ""
            result.append(
                dict(
                    path=label,
                    event=t0,
                    duration=h,
                    btjd=centers[j],
                    during=fine[j, inside].max(),
                    coarse=coarse[j, inside].max(),
                    closest_minutes=near,
                )
            )
    write("cmtep.csv", result)
    print(
        len(result), max(r["during"] for r in result), max(r["coarse"] for r in result)
    )
    for j in sorted({r["event"] for r in result}):
        rows = sorted(
            (r for r in result if r["event"] == j and r["closest_minutes"] != ""),
            key=lambda r: abs(r["closest_minutes"]),
        )
        print(
            j,
            len(rows),
            [
                (r["path"], r["closest_minutes"])
                for r in rows
                if r == rows[0] or r["path"] in ("original", "plane_sap6")
            ],
        )


if __name__ == "__main__":
    run()
