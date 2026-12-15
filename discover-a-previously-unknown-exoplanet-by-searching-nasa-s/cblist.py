"""Reproduce a sample of detached binary systems for a search using the motion of the primary star."""

from beatlist import read, write, Path
from collections import Counter
from astropy.coordinates import SkyCoord
import csv, requests, re, sys, gzip

base = Path(__file__).parent
url = "https://keplerebs.villanova.edu/"
cols = "kic p perr bjd0 bjd0err pdepth sdepth pwidth swidth sep morph ra dec kmag keff".split()
known = ["10020423", "6762829", "9837578", "12644769", "12351927", "9632895"]


def fetch():
    with requests.Session() as s:
        form = s.get(url + "search", timeout=45)
        form.raise_for_status()
        key = re.search(
            r"name=['\"]csrfmiddlewaretoken['\"] value=['\"]([a-zA-Z0-9]+)", form.text
        ).group(1)
        d = {k: "" for k in re.findall(r'type="text" name="([^"]+)"', form.text)}
        d.update(
            {
                "format": "file_csv",
                "perpage": "50",
                "csrfmiddlewaretoken": key,
                "sort": "p",
            }
        )
        d.update(
            {
                k: "on"
                for k in [
                    "campaign_-2",
                    "search_etvlong",
                    "search_etvshort",
                    "search_incat1",
                ]
                + ["col_" + c for c in cols]
            }
        )
        z = s.post(
            url + "process_search",
            headers={"Referer": form.url},
            files={k: (None, v) for k, v in d.items()},
            timeout=150,
        )
        z.raise_for_status()
        assert z.text.startswith("##") and "#KIC,period" in z.text
        Path("ebfull.csv").write_bytes(z.content)
    q = "select pl_name,hostname,ra,dec,pl_orbper,pl_tranmid,pl_trandur,pl_rade,st_mass,st_rad,cb_flag from pscomppars where cb_flag = 1 and tran_flag=1 order by pl_name"
    a = requests.get(
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        params=dict(query=q, format="csv"),
        timeout=85,
    )
    a.raise_for_status()
    Path("circ.csv").write_bytes(a.content)


def pack():
    s = Path("ebfull.csv").read_text().splitlines()
    data = "\n".join(v for v in s if v.strip() and not v.startswith("##")) + "\n"
    Path("cbeb.csv.gz").write_bytes(gzip.compress(data.encode(), mtime=0))
    Path("cbknown.csv").write_bytes(Path("circ.csv").read_bytes())


def coords(rows, a, b):
    return SkyCoord(
        [float(r[a]) for r in rows], [float(r[b]) for r in rows], unit="deg"
    )


def find(f):
    return Path(f) if Path(f).is_file() else base / f


def sample():
    with gzip.open(find("cbeb.csv.gz"), "rt") as f:
        rows = list(csv.DictReader(f))
    counts = Counter(v["#KIC"] for v in rows)
    stars = [v for v in rows if float(v["RA"]) > 0]
    planets = read(find("cbknown.csv"))
    x, y, _ = coords(planets, "ra", "dec").match_to_catalog_sky(
        coords(stars, "RA", "DEC")
    )
    prior = {
        stars[j]["#KIC"]: r
        for j, z, r in zip(x, y.arcsec, planets)
        if z <= 20 and r["pl_name"].endswith(" b")
    }
    assert set(known) <= prior.keys()
    used = {
        u["kic"]
        for name in ("beatstars.csv", "chainstars.csv")
        for u in read(base / name)
    }
    result = []
    controls = []
    for v in stars:
        k = v["#KIC"]
        p, d, s, a, b, sep, mag = [
            float(v[f])
            for f in ("period", "pdepth", "sdepth", "pwidth", "swidth", "sep", "kmag")
        ]
        fields = dict(
            kic=k,
            p=p,
            t0=float(v["bjd0"]) - 54833,
            pdepth=d,
            sdepth=s,
            pwidth=a,
            swidth=b,
            sep=sep,
            kmag=mag,
            morph=v["morph"],
        )
        if k in known:
            g = prior[k]
            controls.append(
                dict(**fields, planet=g["pl_name"], planet_p=g["pl_orbper"])
            )
        if k in prior or k in used or counts[k] > 1:
            continue
        if (
            5 <= p <= 25
            and 0 < a < 0.1
            and 0 < b < 0.1
            and d > 0.02
            and 0.0005 < s < 0.65 * d
            and abs(sep - 0.5) < 0.012
            and 0 < mag < 15
        ):
            result.append(fields)
    assert len(controls) == 6
    controls.sort(key=lambda v: known.index(v["kic"]))
    result.sort(key=lambda v: (v["kmag"], v["kic"]))
    write("cbcontrols.csv", controls)
    write("cbstars.csv", result)
    print(
        "catalog rows",
        len(rows),
        "KICs",
        len(counts),
        "matched systems",
        len(prior),
        "controls",
        len(controls),
        "test fields",
        len(result),
    )


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    if "--pack" in sys.argv:
        pack()
    sample()
