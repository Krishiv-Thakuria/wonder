"""Fetch QLP measurements only in seasons missing from the search."""

from broad_hosts import files, stars, base, Path
from gj_near import get
from hipqlp import fits, check, np
from measure import write
import requests, csv, json, time


def go():
    evidence = []
    for l in (base / "bridge.txt").read_text().splitlines():
        k, ra, dec = l.split()
        fs = sum(files(next(s for s in stars if s.startswith(k + "\t"))), [])
        prior = {int(f.split("-")[1][1:]) for f in fs}
        v = max(
            [
                r
                for r in csv.DictReader(open(base / "bridges.csv"))
                if r["tic"] == k and r["sign"] == "1"
            ],
            key=lambda r: float(r["held_z"]),
        )
        p, e, d = [float(v[x]) for x in ("period", "epoch", "width")]
        path = Path(k + "_sky.json")
        if not path.exists():
            r = requests.get(
                "https://mast.stsci.edu/tesscut/api/v0.1/sector",
                params={"ra": ra, "dec": dec},
                timeout=90,
            )
            r.raise_for_status()
            path.write_bytes(r.content)
        sectors = sorted(
            {
                int(z["sector"])
                for z in json.loads(path.read_text())["results"]
                if int(z["sector"]) < 98
            }
            - prior
        )
        print(k, sectors, p, flush=True)
        for s in sectors:
            try:
                name = get(int(k), s)
            except requests.HTTPError as ex:
                if ex.response.status_code != 404:
                    raise
                print(k, s, "missing", flush=True)
                continue
            a = fits.getdata(name, 1)
            for col in [
                "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX",
                "SAP_FLUX",
            ]:
                t, y = a["TIME"], a[col].astype(float)
                ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
                for mask in (
                    next(v for v in stars if v.startswith(k + "\t"))
                    .split()[1]
                    .split("|")
                ):
                    u, epoch, h = map(float, mask.split(","))
                    ok &= abs((t - (epoch - 2457000) + u / 2) % u - u / 2) > max(
                        0.06, 0.9 * h / 24
                    )
                if sum(ok) < 100:
                    continue
                q = check(t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1), p, e, d)
                for n, dep in q:
                    evidence.append(
                        dict(tic=k, sector=s, product=col, cycle=n, ppm=dep)
                    )
                print(
                    s,
                    col,
                    len(q),
                    round(q[:, 1].mean(), 2) if len(q) else "-",
                    flush=True,
                )
            if evidence:
                write("bridge_epochs.csv", evidence)


if __name__ == "__main__":
    go()
