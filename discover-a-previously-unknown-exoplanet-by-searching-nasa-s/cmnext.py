"""Compare future conjunctions and project the center of the Earth into arrival time."""

from cmspan import depth, np
from cmwindow import source, write, e, p, pb, ep
from astropy.time import Time
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.constants import c
from astropy.utils import iers
from astropy import units as u

iers.conf.auto_download = False

# Nominal sector date ranges from the NASA TESS Science Support Center,
# https://heasarc.gsfc.nasa.gov/docs/tess/sector.html
ranges = {
    117: ("2027-05-10", "2027-06-07"),
    118: ("2027-06-07", "2027-07-03"),
    121: ("2027-08-23", "2027-09-19"),
    122: ("2027-09-19", "2027-10-17"),
    123: ("2027-10-17", "2027-11-15"),
    124: ("2027-11-15", "2027-12-14"),
    128: ("2028-03-04", "2028-03-30"),
    129: ("2028-03-30", "2028-04-25"),
    130: ("2028-04-25", "2028-05-22"),
    131: ("2028-05-22", "2028-06-19"),
}


def fits():
    for suffix in ["sap6", "pdc6", "sap0", "pdc0"]:
        for r in source(f"cmquiet_{suffix}.csv"):
            if r["omit"] == "none":
                yield r["group"] + "_" + suffix, r
    for r in source("cmjointbest.csv"):
        yield "flex_" + r["key"] + r["ref"], r
    yield "original", source("cmshape.csv")[0]


def to_utc(btjd):
    unit = SkyCoord(248.569, 57.1713, unit="deg").cartesian.xyz.value
    jd = 2457000 + np.array(btjd)
    clock = Time(jd, format="jd", scale="tdb")
    for _ in range(3):
        xyz = get_body_barycentric("earth", clock).xyz
        dt = (np.dot(unit, xyz) / c).to_value(u.day)
        clock = Time(jd - dt, format="jd", scale="tdb")
    return clock.utc.isot


def pointing():
    from tess_stars2px import tess_stars2px_function_entry

    result = tess_stars2px_function_entry(199574208, 248.569, 57.1713)
    rows = []
    for sec, cam, ccd, col, row in zip(*result[3:8]):
        if sec < 117 or sec > 131:
            continue
        l, h = ranges[sec]
        rows.append(
            dict(sector=sec, first=l, last=h, camera=cam, ccd=ccd, col=col, row=row)
        )
    assert {v["sector"] for v in rows} == set(ranges)
    write("cmnextpoint.csv", rows)


def run():
    pointing()
    ns = np.arange(75, 94)
    ticks = np.arange(-1080, 1081)
    t = e + p * ns[:, None] + ticks / 1440
    ok = abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047
    models = list(fits())
    all_curves = []
    events = []
    for label, row in models:
        z = depth(t.ravel(), row, h=0.025).reshape((2, *t.shape))
        all_curves.append(z.sum(0))
        for j in range(2):
            for i, n in enumerate(ns):
                q = z[j, i]
                g = np.flatnonzero(q > 100)
                assert q[0] == 0 and q[-1] == 0
                for block in np.split(g, np.flatnonzero(np.diff(g) > 1) + 1):
                    if not len(block):
                        continue
                    good = block[ok[i, block]]
                    k = block[np.argmax(q[block])]
                    events.append(
                        dict(
                            model=label,
                            cycle=n,
                            star=j + 1,
                            first=t[i, block[0]],
                            peak=t[i, k],
                            end=t[i, block[-1]],
                            minutes=len(block),
                            depth=q[k],
                            unmasked=len(good),
                            clear_depth=q[good].max(initial=0.0),
                        )
                    )
    coords = [v[k] for v in events for k in ["first", "peak", "end"]]
    iso = to_utc(coords).reshape(-1, 3)
    for row, times in zip(events, iso):
        row.update(dict(zip(["utc_first", "utc_peak", "utc_end"], times)))
    write("cmnextevents.csv", events)
    z = np.array(all_curves)
    windows = []
    for i, n in enumerate(ns):
        # Compare all 12 constrained variants. The other five are diagnostic.
        low = z[:12, i].min(0)
        ref = z[0, i]
        above = ok[i] & (low >= 700)
        groups = np.flatnonzero(above)
        label = to_utc([e + p * n])[0][:10]
        secs = [str(k) for k, (l, h) in ranges.items() if l <= label <= h]
        print(
            n,
            label,
            ",".join(secs),
            sum(above),
            sum(ok[i] & (ref >= 700)),
            sum(ok[i] & (z[:, i].min(0) >= 700)),
        )
        for g in np.split(groups, np.flatnonzero(np.diff(groups) > 1) + 1):
            if len(g) < 2:
                continue
            start, mid, end = to_utc([t[i, g[0]], t[i, g[len(g) // 2]], t[i, g[-1]]])
            windows.append(
                dict(
                    cycle=n,
                    sector=" ".join(secs),
                    minutes=len(g),
                    first=t[i, g[0]],
                    end=t[i, g[-1]],
                    start_utc=start,
                    mid_utc=mid,
                    end_utc=end,
                    min_simple=low[g].min(),
                    max_simple=z[:12, i, g].max(),
                    min_all=z[:, i, g].min(),
                    min_flex=z[12:16, i, g].min(),
                    min_original=z[-1, i, g].min(),
                )
            )
    write("cmnextwindows.csv", windows)


if __name__ == "__main__":
    run()
