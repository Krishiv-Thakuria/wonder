"""Known and pipeline signals near single candidate hosts."""

from raycatalog import source, fetch, Path, columns, requests, time, read, write
from insideplan import prefix
from astropy.coordinates import SkyCoord
from astropy import units
from sunrise import exposure, np
import sys


def gather():
    hosts = source("insideplan.csv")
    keys = {r["kic"] for r in hosts}
    for stem, table, names in [
        ("kois", "cumulative", columns + ",ra,dec"),
        ("planets", "ps", "ra,dec,pl_name,pl_orbper,pl_tranmid,pl_trandur,disc_year"),
    ]:
        cached = Path("all_ray" + stem + ".csv")
        if not cached.is_file():
            q = (
                "select "
                + names
                + " from "
                + table
                + (" where default_flag=1" if table == "ps" else "")
            )
            time.sleep(4)
            answer = requests.get(
                "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
                params=dict(query=q, format="csv"),
                timeout=150,
            )
            answer.raise_for_status()
            assert answer.text.startswith(names.split(",")[0])
            cached.write_bytes(answer.content)
        data = read(cached)
        if table == "cumulative":
            objects = [r for r in data if r["kepid"] in keys]
            kois = {r["kepid"]: r for r in objects}
            print(len(keys - set(kois)), "outside cumulative")
        else:

            def sky(rows):
                return SkyCoord(
                    *[[float(t[x]) for t in rows] for x in ["ra", "dec"]], unit="deg"
                )

            i, j, d, _ = sky(data).search_around_sky(
                sky(list(kois.values())), 30 * units.arcsec
            )
            objects = [
                dict(kepid=list(kois)[ii], arcsec=z.arcsec, **data[jj])
                for ii, jj, z in zip(i, j, d)
            ]
        write("inside" + stem + ".csv", objects)
    results = []
    for i in range(4):
        stem = f"catpart{i}_"
        write(stem + "hosts.csv", hosts[i * 64 : (i + 1) * 64])
        fetch(stem + "hosts.csv", stem + "tce.csv", stem)
        results.extend(read(stem + "tce.csv"))
    write("insidetce.csv", results)


def known():
    bank = {}

    def add(k, name, p, t, h):
        if p and float(p) > 0:
            bank.setdefault(k, []).append((name, float(p), t, float(h or 0) / 24.0))

    for v in source("insideplan.csv"):
        add(v["kic"], v["koi"], v["p"], float(v["t"]), v["dur"])
    for v in source("insidekois.csv"):
        add(
            v["kepid"],
            v["kepoi_name"],
            v["koi_period"],
            float(v["koi_time0bk"]),
            v["koi_duration"],
        )
    for v in source("insideplanets.csv"):
        add(
            v["kepid"],
            v["pl_name"],
            v["pl_orbper"],
            float(v["pl_tranmid"]) - 2454833.0 if v["pl_tranmid"] else None,
            v["pl_trandur"],
        )
    for v in source("insidetce.csv"):
        add(
            v["kic"],
            v["table"] + "_" + v["n"],
            v["period"],
            float(v["epoch"]),
            v["hours"],
        )
    return bank


def cross(batch):
    stem = prefix(batch)
    db = known()
    out = []

    def centers(p, e):
        return e + np.arange(np.ceil((125 - e) / p), np.ceil((1600 - e) / p)) * p

    for r in source(stem + "pred.csv"):
        p, e, d = [float(r[k]) for k in ["p", "e", "width"]]
        v = centers(p, e)
        checks = []
        for name, q, x, h in db[r["kic"]]:
            a = b = 0
            if x is not None and h > 0:
                u = centers(q, x)
                a = sum(
                    abs((v - x + q / 2) % q - q / 2) < (d + h + exposure) / 2
                ) / len(v)
                b = sum(
                    abs((u - e + p / 2) % p - p / 2) < (d + h + exposure) / 2
                ) / max(1, len(u))
            checks.append((name, q, abs(p / q - 1), a, b))
        near = min(checks, key=lambda v: v[2])
        match = max(checks, key=lambda v: (v[3], v[4]))
        out.append(
            dict(
                **{k: r[k] for k in ["kic", "rank", "sign", "p"]},
                nearest=near[0],
                period=near[1],
                relative=near[2],
                overlap=match[0] if match[3] > 0 else "",
                forecast=match[3],
                other=match[4],
            )
        )
    write(stem + "cross.csv", out)
    print(
        "close or overlapping",
        sum(r["relative"] < 0.0017 or r["forecast"] > 0.5 for r in out),
        len(out),
    )


if __name__ == "__main__":
    if sys.argv[1] == "--gather":
        gather()
    else:
        cross(int(sys.argv[1]))
