"""Cross-match existing K2 and TESS forecasts with public CHEOPS visit metadata."""

from beatlist import read, write, Path
import hashlib, requests, json, sys
from astropy.coordinates import SkyCoord
import numpy as np
from collections import Counter, defaultdict

base = Path(__file__).parent
url = "https://cheops-webapp-pg.obsuksprd2.unige.ch/"
toi = "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv"
columns = "visit_id obj_id_catname file_key bjd_start bjd_end ra_deg dec_deg obs_exptime obs_nexp status_published db_lc_available".split()
tables = [
    "predictions109",
    "predictions54",
    "skiptrain",
    "k2predictions",
    "companions32",
    "backpred",
]


def columns_as_lists(reply, names):
    fields = {}
    for v in reply["parameters"]:
        k = v["variableName"]
        if k in names:
            fields[k] = next(
                a for field, a in v.items() if field.endswith("Values") and a
            )
    assert set(fields) == set(names) and len(set(map(len, fields.values()))) == 1
    return fields


def query():
    params = dict(
        limit="10000",
        filters=json.dumps({"status_published": {"equal": [True]}}),
        sort="{}",
    )
    r = requests.get(
        url + "search",
        params=params,
        headers={"Accept": "application/json"},
        timeout=160,
    )
    r.raise_for_status()
    data = columns_as_lists(r.json(), columns)
    rows = [
        dict(zip(columns, w)) for w in zip(*[data[k] for k in columns], strict=True)
    ]
    print("public visits", len(rows))
    assert len(rows) < 10000 and all(r["status_published"] for r in rows)
    write("cheops.csv", rows)
    r = requests.get(toi, timeout=90)
    r.raise_for_status()
    Path("cheopstoi.csv").write_text(r.content.decode("utf-8-sig"))


def clocks():
    out = defaultdict(list)
    for tag in tables:
        for v in read(base / (tag + ".csv")):
            out[v["tic"]].append(dict(source=tag, **v))
    return out


def survey():
    a = clocks()
    fields = {
        v["tic"]: dict(tic=v["tic"], ra=v["ra"], dec=v["dec"], origin=tag)
        for tag in ["twohosts", "backhosts"]
        for v in read(base / (tag + ".csv"))
        if v["tic"] in a
    }
    for r in read("cheopstoi.csv"):
        k = r["TIC ID"]
        if k not in a or k in fields:
            continue
        c = SkyCoord(r["RA"], r["Dec"], unit=("hourangle", "deg"))
        fields[k] = dict(tic=k, ra=c.ra.deg, dec=c.dec.deg, origin="TOI")
    assert set(fields) == set(a)
    s = read("cheops.csv")
    cat = SkyCoord(
        *np.array([(u["ra"], u["dec"]) for u in fields.values()], float).T, unit="deg"
    )
    obs = SkyCoord(
        *np.array([(v["ra_deg"], v["dec_deg"]) for v in s], float).T, unit="deg"
    )
    idx, sep, _ = obs.match_to_catalog_sky(cat)
    matches = []
    for i in np.flatnonzero(sep.arcsec < 30.0):
        if s[i]["db_lc_available"] != "True" or s[i]["status_published"] != "True":
            continue
        k = list(fields)[idx[i]]
        matches.append(dict(tic=k, arcsec=sep.arcsec[i], **s[i]))
    write(
        "cheopsvisits.csv",
        sorted(matches, key=lambda v: (int(v["tic"]), float(v["bjd_start"]))),
    )
    for k, v in fields.items():
        v["nearest_deg"] = np.min(obs.separation(cat[list(fields).index(k)]).deg)
    write("cheopsfields.csv", list(fields.values()))
    print("sources", len(a), "visits", len(s), "matched", len(matches))


def plans():
    visits = read("cheopsvisits.csv")
    unique = {r["file_key"] for r in visits}
    assert len(unique) == len(visits)
    grouped = defaultdict(list)
    for v in visits:
        assert v["status_published"] == v["db_lc_available"] == "True"
        assert float(v["arcsec"]) < 30
        k = v["tic"]
        grouped[k].append(
            (
                float(v["bjd_start"]) - 2457000,
                float(v["bjd_end"]) - 2457000,
                v["file_key"],
            )
        )
    masters = {
        v["tic"]: v
        for g in ["backhosts", "twohosts", "sample109"]
        for v in read(base / (g + ".csv"))
    }
    data = clocks()
    rows = []
    for k, L in grouped.items():
        for r in data[k]:
            for mode in ["", "fit_"] if r["source"] == "backpred" else [""]:
                p, e, d = map(
                    float,
                    [
                        r[mode + "period"],
                        r[mode + "epoch"],
                        r.get("width", r.get("duration")),
                    ],
                )
                assert 0.02 < d < 1 and p > 0
                centers = set()
                inside = set()
                complete = set()
                for low, hi, f in L:
                    assert 0 <= hi - low < 90
                    for m in range(
                        int(np.ceil((low - e) / p)), int(np.floor((hi - e) / p)) + 1
                    ):
                        u = e + p * m
                        centers.add(m)
                        if low + d * 0.65 <= u <= hi - d * 0.65:
                            inside.add(m)
                        if low + d * 1.65 <= u <= hi - d * 1.65:
                            complete.add(m)
                rows.append(
                    dict(
                        id=len(rows) + 1,
                        tic=k,
                        source=r["source"],
                        timing="refit" if mode else "initial",
                        sign=r["sign"],
                        rank=r["rank"],
                        period=p,
                        epoch=e,
                        width=d,
                        centers=len(centers),
                        partial=len(inside),
                        full=len(complete),
                    )
                )
    masks = [dict(tic=k, masks=masters[k]["masks"]) for k in grouped]
    write("cheopsmasks.csv", masks)
    write("cheopsplan.csv", rows)
    print(
        "targets",
        len(masks),
        "visits",
        len(visits),
        "clock rows",
        len(rows),
        Counter(v["source"] for v in rows),
    )
    for field in ["centers", "partial", "full"]:
        q = [r for r in rows if r[field] >= 3]
        print(
            field,
            len(q),
            "dips",
            sum(r["sign"] == "1" for r in q),
            "TICs",
            Counter(r["tic"] for r in q),
        )
    for v in sorted((r for r in rows if r["sign"] == "1"), key=lambda r: -r["full"])[
        :5
    ]:
        print(
            v["id"],
            v["tic"],
            v["rank"],
            round(v["period"], 5),
            v["centers"],
            v["partial"],
            v["full"],
        )
    print("plan sha", hashlib.sha256(Path("cheopsplan.csv").read_bytes()).hexdigest())


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        query()
    if "--fetch" in sys.argv or "--local" in sys.argv:
        survey()
    plans()
