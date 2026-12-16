"""Cross-check the Kepler searches against historic automated events, KOIs and confirmed objects."""

from beattce import fetch
from dawnload import source, Path, write, read, time, sys
from beatlist import requests, columns


def prepare():
    stars = source("dawnplan.csv")
    for g in range(1, 6):
        tag = f"ray{g:02}_"
        tab = [v for v in stars if int(v["group"]) == g]
        write(tag + "list.csv", tab)
        if not Path(tag + "tce.csv").exists():
            fetch(tag + "list.csv", tag + "tce.csv", tag)
    keys = {r["kic"] for r in stars}
    for filename, table, fields in [
        ("raykois.csv", "cumulative", columns + ",ra,dec"),
        (
            "rayplanets.csv",
            "ps",
            "ra,dec,pl_name,pl_orbper,pl_tranmid,pl_trandur,disc_year",
        ),
    ]:
        if not Path(filename).exists():
            time.sleep(3)
            query = (
                "select "
                + fields
                + " from "
                + table
                + (" where default_flag=1" if table == "ps" else "")
            )
            r = requests.get(
                "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
                params={"query": query, "format": "csv"},
                timeout=125,
            )
            r.raise_for_status()
            assert r.text.startswith(fields.split(",")[0]), r.text[:100]
            f = Path("all_" + filename)
            f.write_bytes(r.content)
            if table == "ps":
                from astropy.coordinates import SkyCoord
                from astropy import units

                kois = {v["kepid"]: v for v in read("raykois.csv")}
                assert set(kois) == keys
                ps = read(f)

                def sky(rows):
                    return SkyCoord(
                        *[[float(v[k]) for v in rows] for k in ["ra", "dec"]],
                        unit="deg",
                    )

                i, j, d, _ = sky(ps).search_around_sky(
                    sky(list(kois.values())), 30.0 * units.arcsec
                )
                data = [
                    dict(kepid=list(kois)[ii], arcsec=sep.arcsec, **ps[jj])
                    for ii, jj, sep in zip(i, j, d)
                ]
            else:
                data = [r for r in read(f) if r["kepid"] in keys]
            write(filename, data)
            print(table, len(data), flush=True)
    rows = sum([read(f"ray{g:02}_tce.csv") for g in range(1, 6)], [])
    assert {r["kic"] for r in rows} <= keys
    write("raytces.csv", rows)


if __name__ == "__main__":
    prepare()
