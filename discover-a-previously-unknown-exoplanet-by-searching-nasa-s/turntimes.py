"""Select measured transit centers only for masking known signals."""

from dawnload import source, write, Path, requests
import csv


def build():
    file = Path("turncenters.tsv")
    targets = source("turnmask.csv")
    by = {t["koi"]: t for t in targets}
    assert len(by) == len(targets)
    if not file.is_file():
        params = {
            "-source": "J/ApJS/225/9/table3",
            "-out.all": "1",
            "-out.max": 50000,
            "KOI": ",".join(by),
        }
        a = requests.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params=params, timeout=125
        )
        a.raise_for_status()
        assert b"recno" in a.content
        file.write_bytes(a.content)
    rows = list(
        csv.DictReader(
            [v for v in file.read_text().splitlines() if v.strip() and v[0] != "#"],
            delimiter="\t",
        )
    )[2:]
    assert 0 < len(rows) < 50000
    out = []
    for v in rows:
        koi = v["KOI"].strip()
        if int(v["Out"]) or v["f_O-C"].strip() or not v["O-C"].strip():
            continue
        r = by[koi]
        t = float(v["tn"]) + 67 + float(v["O-C"]) / 1440
        p, e, d = map(float, [r["p"], r["t"], r["dur"]])
        offset = (t - e + p / 2) % p - p / 2
        if abs(offset) > 0.18 * p:
            continue
        out.append(
            dict(
                kic=r["kic"],
                koi=koi,
                cycle=round((t - e) / p),
                measured=t,
                offset=offset,
                overlap=v["Over"],
            )
        )
    assert len(set((u["koi"], u["cycle"]) for u in out)) == len(out)
    write("turntimes.csv", out)
    print(
        len(rows),
        len(out),
        len(set(u["koi"] for u in out)),
        max(abs(v["offset"]) for v in out),
    )


if __name__ == "__main__":
    build()
