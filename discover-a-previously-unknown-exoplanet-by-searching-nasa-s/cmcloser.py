"""Choose new field controls using only MIT target tables and MAST filenames."""

from compact109 import Path, np, write, read, base, hashlib, requests, sector, time, sys
from emberlists import fetch
from collections import Counter, defaultdict
import csv, files109


def select():
    if len(sys.argv) > 1:
        files109.root = Path(sys.argv[1])
    visits = sorted({int(r["sector"]) for r in read(base / "cmcontrol.csv")})
    skip = {r["tic"] for r in read(base / "cmcontrolfiles.csv")}
    data = defaultdict(list)
    manifest = []
    for s in visits:
        f = Path(f"all_targets_S{s:03d}_v1.csv")
        u = "https://tess.mit.edu/public/target_lists/2m/" + f.name
        b = fetch(f, u)
        manifest.append(dict(sector=s, url=u, sha=hashlib.sha256(b).hexdigest()))
        table = list(
            csv.DictReader(
                v for v in b.decode().splitlines() if v and not v.startswith("#")
            )
        )
        a = next(v for v in table if v["TICID"] == "199574208")
        for v in table:
            k = v["TICID"]
            if k in skip or v["CCD"] != a["CCD"] or v["Camera"] != a["Camera"]:
                continue
            if not 8.5 < float(v["Tmag"]) < 12:
                continue
            dx = (float(v["RA"]) - float(a["RA"])) * 0.542
            dy = float(v["Dec"]) - float(a["Dec"])
            d = np.hypot(dx, dy)
            if not 0.15 < d < 3:
                continue
            data[k].append(
                dict(
                    tic=k, sector=s, deg=d, mag=v["Tmag"], cam=v["Camera"], ccd=v["CCD"]
                )
            )
    names = files109.catalog(which=visits, select=data)
    nm = {(k, sector(f)): f for k, group in names.items() for f in group}
    ranks = sorted(
        (np.mean([r["deg"] for r in d]), k) for k, d in data.items() if len(d) >= 10
    )
    out = []
    for _, k in ranks[:12]:
        for r in data[k]:
            out.append(dict(**r, name=nm[k, r["sector"]]))
    counts = Counter(r["sector"] for r in out)
    print(len(ranks), len(out), sorted(counts.items()))
    assert len(counts) == 14
    write("cmcloserlist.csv", out)
    write("cmclosermanifest.csv", manifest)


if __name__ == "__main__":
    select()
