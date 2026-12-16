"""Known transits and automated events that may explain a period."""

from raycatalog import fetch, read, write, Path, requests, columns, time, source, sys
from astropy.coordinates import SkyCoord
from astropy import units
import numpy as np
from sunrise import exposure


def gather():
    keys = {v["kic"] for v in source("turnfields.csv")}
    if not Path("turntce.csv").is_file():
        write("turnhosts.csv", [dict(kic=k) for k in sorted(keys)])
        fetch("turnhosts.csv", "turntce.csv", "turn_")
    for stem, table, names in [
        ("kois", "cumulative", columns + ",ra,dec"),
        ("planets", "ps", "ra,dec,pl_name,pl_orbper,pl_tranmid,pl_trandur,disc_year"),
    ]:
        cached = Path("all_ray" + stem + ".csv")
        if not cached.is_file():
            query = (
                "select "
                + names
                + " from "
                + table
                + (" where default_flag=1" if table == "ps" else "")
            )
            time.sleep(4)
            r = requests.get(
                "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
                params=dict(query=query, format="csv"),
                timeout=150,
            )
            r.raise_for_status()
            assert r.text.startswith(names.split(",")[0])
            cached.write_bytes(r.content)
        rows = read(cached)
        if table == "cumulative":
            objects = [v for v in rows if v["kepid"] in keys]
            kois = {v["kepid"]: v for v in objects}
            assert set(kois) == keys
        else:

            def sky(a):
                return SkyCoord(
                    *[[float(v[x]) for v in a] for x in ["ra", "dec"]], unit="deg"
                )

            i, j, d, _ = sky(rows).search_around_sky(
                sky(list(kois.values())), 30 * units.arcsec
            )
            objects = [
                dict(kepid=list(kois)[ii], arcsec=z.arcsec, **rows[jj])
                for ii, jj, z in zip(i, j, d)
            ]
        write("turn" + stem + ".csv", objects)
        print(stem, len(objects), flush=True)


def signals(k):
    for r in source("turnkois.csv"):
        if r["kepid"] == k:
            yield (
                r["kepoi_name"],
                float(r["koi_period"]),
                float(r["koi_time0bk"]),
                float(r["koi_duration"]) / 24,
            )
    for r in source("turntce.csv"):
        if r["kic"] == k:
            yield (
                r["table"] + "_" + r["n"],
                float(r["period"]),
                float(r["epoch"]),
                float(r["hours"]) / 24,
            )
    for r in source("turnplanets.csv"):
        if r["kepid"] == k and r["pl_orbper"]:
            yield (
                r["pl_name"],
                float(r["pl_orbper"]),
                float(r["pl_tranmid"]) - 2454833.0 if r["pl_tranmid"] else None,
                float(r["pl_trandur"] or 0) / 24,
            )


def cross():
    from turnsearch import periods

    def centers(p, e, low, high):
        return e + np.arange(np.ceil((low - e) / p), np.ceil((high - e) / p)) * p

    bank = {v["kic"]: list(signals(v["kic"])) for v in source("turnfields.csv")}
    results = []
    for r in source("turnpred.csv"):
        p, e, d = map(float, [r["p"], r["e"], r["width"]])
        start, end = periods[r["mode"]]
        lo = 120 + start * 86
        hi = 120 + (end + 1) * 86
        t = centers(p, e, lo, hi)
        near = []
        for name, q, x, w in bank[r["kic"]]:
            if q <= 0:
                continue
            a = b = 0
            if x is not None and w:
                tol = (d + w + exposure) / 2
                u = centers(q, x, lo, hi)
                a = (abs((t - x + q / 2) % q - q / 2) < tol).sum() / max(1, len(t))
                b = (abs((u - e + p / 2) % p - p / 2) < tol).sum() / max(1, len(u))
            near.append((name, q, abs(p / q - 1), a, b, min(a, b)))
        distance = min(near, key=lambda z: z[2])
        match = max(near, key=lambda z: z[5])
        results.append(
            dict(
                **{x: r[x] for x in ["kic", "mode", "sign", "rank", "p"]},
                nearest=distance[0],
                near_period=distance[1],
                fraction=distance[2],
                overlap=match[0] if match[5] > 0 else "",
                candidate_fraction=match[3],
                known_fraction=match[4],
            )
        )
    print(
        len(results),
        sum(r["fraction"] < 0.0017 for r in results),
        sum(r["candidate_fraction"] > 0.5 for r in results),
    )
    write("turncross.csv", results)


if __name__ == "__main__":
    if "--gather" in sys.argv:
        gather()
    else:
        cross()
