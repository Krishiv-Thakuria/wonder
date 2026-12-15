"""Select systems observed by K2 in multiple campaigns and TESS in multiple sectors."""

from choose109 import read, base, Path, write, catalog, defaultdict
import requests


def archive():
    f = Path("k2worlds.csv")
    if not f.exists():
        q = "select epic_hostname,tic_id,disposition,k2_campaigns,pl_name,pl_orbper,pl_tranmid,pl_trandur,st_rad,st_mass,sy_tmag,sy_kepmag,ra,dec,default_flag from k2pandc"
        res = requests.get(
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
            params=dict(query=q, format="csv"),
            timeout=90,
        )
        res.raise_for_status()
        assert res.text.startswith("epic_hostname")
        f.write_text(res.text)
    return read(f)


def previously_used():
    skip = {r["tic"] for r in read(base / "sample109.csv")}
    for f in ("batch.tsv", "hosts.txt", "additional.tsv"):
        skip.update(
            r.split()[0] for r in (base / f).read_text().splitlines() if r.strip()
        )
    return skip


def select(reverse=False):
    groups = defaultdict(list)
    for r in archive():
        if r["tic_id"].startswith("TIC ") and r["epic_hostname"].startswith("EPIC "):
            groups[r["tic_id"][4:]].append(r)
    earlier = previously_used()
    if reverse:
        earlier.update(r["tic"] for r in read(base / "twohosts.csv"))
    fs = catalog(select=groups)
    tp = defaultdict(set)
    tm = defaultdict(set)

    def register(tic, p, e, d, use):
        p, e, d = [float(v or 0) for v in (p, e, d)]
        if p <= 0:
            return
        tp[tic].add(p)
        if use and 2400000 < e < 2500000 and 0 <= d < 8 * p:
            tm[tic].add((p, e - 2457000, d or 2.5))

    for name in ("toi", "ctoi", "ps"):
        for v in read(name + ".csv"):
            k = v.get("TIC ID", v.get("tic_id", "")).replace("TIC ", "")
            if k not in groups:
                continue
            register(
                k,
                v.get("Period (days)", v.get("pl_orbper", "")),
                v.get("Epoch (BJD)", v.get("Transit Epoch (BJD)", "")),
                v.get("Duration (hours)", v.get("Duration (hrs)", "")),
                True,
            )

    out = []
    for k, group in groups.items():
        if k in earlier or len(fs[k]) < 2:
            continue
        eps = {v["epic_hostname"][5:] for v in group}
        if len(eps) != 1:
            continue
        epic = next(iter(eps))
        if not epic.isdigit() or len(epic) != 9:
            continue
        candidates = sorted(
            [
                v
                for v in group
                if v["default_flag"] == "1"
                and v["disposition"] in ("CONFIRMED", "CANDIDATE")
                and v["pl_orbper"]
            ],
            key=lambda v: (v["disposition"] != "CONFIRMED", v["pl_name"]),
        )
        if not candidates:
            continue
        campaigns = set()
        for v in candidates:
            campaigns.update(
                int(a) for a in v["k2_campaigns"].split(",") if a.strip().isdecimal()
            )
        if reverse:
            if any(
                c not in {1, 2, 3, 4, 5, 6, 7, 8, 12, 13, 14, 15, 16, 17, 18}
                for c in campaigns
            ):
                continue
            ss = sorted(int(n.split("-")[1][1:]) for n in fs[k])
            if len(campaigns) != 1 or len(ss) < 3 or ss[-1] - ss[0] < 24:
                continue
        else:
            campaigns &= {5, 6, 16, 17, 18}
            if len(campaigns) < 2:
                continue

        def take(col):
            return next((float(r[col]) for r in candidates if r[col]), 0.0)

        rad, mass, mag = take("st_rad"), take("st_mass"), take("sy_tmag")
        if not (0.12 < rad < 1.65 and 0 < mag < 15.2):
            continue
        if not 0.1 < mass < 2.2:
            mass = rad
        for r in group:
            register(
                k,
                r["pl_orbper"],
                r["pl_tranmid"],
                r["pl_trandur"],
                reverse or r["default_flag"] == "1",
            )
        if not tm[k]:
            continue
        out.append(
            dict(
                tic=k,
                epic=epic,
                star=candidates[0]["pl_name"],
                radius=rad,
                mass=mass,
                tmag=mag,
                ra=candidates[0]["ra"],
                dec=candidates[0]["dec"],
                n_known=len(candidates),
                campaigns=" ".join(map(str, sorted(campaigns))),
                periods=" ".join(map(str, sorted(tp[k]))),
                masks="|".join(",".join(map(str, a)) for a in sorted(tm[k])),
                tess=" ".join(sorted(fs[k])),
            )
        )
    out.sort(key=lambda r: int(r["epic"]))
    assert len({r["epic"] for r in out}) == len(out)
    print(
        "hosts",
        len(out),
        "K2",
        sum(len(r["campaigns"].split()) for r in out),
        "TESS",
        sum(len(r["tess"].split()) for r in out),
    )
    write("backhosts.csv" if reverse else "twohosts.csv", out)


if __name__ == "__main__":
    select()
