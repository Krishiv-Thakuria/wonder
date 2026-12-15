"""Select co-orbital transit opportunities from public catalogs, using no flux values."""

from collections import defaultdict, Counter
from astropy.coordinates import SkyCoord
from astropy import units
import csv, gzip, requests, sys, hashlib
from cheopssample import base, Path, write
from files109 import catalog
from math import floor, ceil

cols = "pl_name,hostname,tic_id,ra,dec,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_trandur,pl_trandurerr1,pl_trandep,pl_rade,pl_bmasse,pl_orbeccen,st_rad,st_mass,sy_tmag,sy_pnum"
query = f"select {cols} from pscomppars where tran_flag=1 and pl_orbper>0 and pl_tranmid is not null and pl_trandur>0 order by pl_name"


def sources():
    s = requests.get(
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        params=dict(query=query, format="csv"),
        timeout=160,
    )
    s.raise_for_status()
    assert s.text.startswith("pl_name")
    Path("worlds.csv").write_bytes(s.content)


def save():
    for key in ["worlds", "cheops"]:
        data = Path(key + ".csv").read_bytes()
        Path("trojan_" + key + ".csv.gz").write_bytes(gzip.compress(data, mtime=0))


def table(key):
    src = Path("trojan_" + key + ".csv.gz")
    with gzip.open(src if src.exists() else base / src, "rt") as h:
        return list(csv.DictReader(h))


def sky(rows, x, y):
    return SkyCoord(
        [float(v[x]) for v in rows], [float(v[y]) for v in rows], unit="deg"
    )


def schedule():
    files = table("cheops")
    newest = {}
    for r in sorted(files, key=lambda r: r["file_key"]):
        if r["status_published"] == r["db_lc_available"] == "True":
            newest[r["file_key"].rsplit("_V", 1)[0]] = r
    visits = list(newest.values())
    worlds = table("worlds")
    a, b, d, _ = sky(worlds, "ra", "dec").search_around_sky(
        sky(visits, "ra_deg", "dec_deg"), 30 * units.arcsec
    )
    by = defaultdict(list)
    for i, j, z in zip(a, b, d.arcsec):
        by[int(j)].append((visits[int(i)], float(z)))
    print(
        len(worlds),
        "planets",
        len(files),
        "CHEOPS files",
        len(visits),
        "visits",
        len(by),
        "matched planets",
    )
    plan = []
    chosen = {}
    keep = set()
    matches = []
    for j in sorted(by):
        h = worlds[j]
        p, e, w = map(float, [h["pl_orbper"], h["pl_tranmid"], h["pl_trandur"]])
        tic = h["tic_id"].replace("TIC ", "")
        w /= 24
        e -= 2457000
        if p / w < 11:
            continue
        for side in (-1, 1):
            ids = {}
            cycles = set()
            times = []
            epoch = e + side * p / 6
            for v, z in sorted(by[j], key=lambda r: r[0]["file_key"]):
                lo = float(v["bjd_start"]) - 2457000 + 1.05 * w
                hi = float(v["bjd_end"]) - 2457000 - 1.05 * w
                for k in range(ceil((lo - epoch) / p), floor((hi - epoch) / p) + 1):
                    cycles.add(k)
                    key = v["file_key"]
                    ids[key] = dict(tic=tic, **v)
                    times.append(
                        dict(file_key=key, cycle=k, mid=epoch + p * k, arcsec=z)
                    )
            if len(cycles) < 4 or len(ids) < 3:
                continue
            assert tic.isdigit()
            tag = len(plan) + 1
            plan.append(
                dict(
                    id=tag,
                    tic=tic,
                    planet=h["pl_name"],
                    side=side,
                    period=p,
                    epoch=epoch,
                    width=0.7 * w,
                    visits=len(ids),
                    cycles=len(cycles),
                )
            )
            keep.add(tic)
            matches.extend(dict(id=tag, **v) for v in times)
            for key, v in ids.items():
                assert chosen.setdefault(key, v) == v
    write("trojanplan.csv", plan)
    write("trojanslots.csv", matches)
    write("trojanvisits.csv", list(chosen.values()))
    masks = [
        dict(tic=h["tic_id"].replace("TIC ", ""), **h)
        for h in worlds
        if h["tic_id"].replace("TIC ", "") in keep
    ]
    write("trojanmasks.csv", masks)
    print(
        len(keep),
        "stars",
        len(set(v["planet"] for v in plan)),
        "anchors",
        len(plan),
        "sides",
        Counter(v["side"] for v in plan),
        len(matches),
        "windows",
        len(chosen),
        "files",
        len(masks),
        "known transits",
    )
    print("hash", hashlib.sha256(Path("trojanplan.csv").read_bytes()).hexdigest())
    if "--tess" in sys.argv:
        z = catalog(select=keep)
        rows = [dict(tic=k, name=u) for k in sorted(z) for u in z[k]]
        write("trojantess.csv", rows)
        print(
            len(rows), "two-minute sectors on", len(z), "stars", sorted(keep - set(z))
        )


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        sources()
    if "--pack" in sys.argv:
        save()
    schedule()
