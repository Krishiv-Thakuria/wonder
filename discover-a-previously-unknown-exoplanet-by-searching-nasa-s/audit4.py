import requests, pathlib

queries = {
    "ps": "select distinct pl_name,pl_orbper,hostname from ps where hostname='Kepler-271'",
    "tce": "select kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,tce_depth from q1_q17_dr25_tce where tce_period between 4.08 and 4.10",
    "kois": "select kepid,kepoi_name,koi_period,koi_time0bk,koi_duration,koi_depth,koi_disposition from cumulative where koi_period between 4.08 and 4.10 or kepid=8280511",
}
for name, q in queries.items():
    r = requests.get(
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        params={"query": q, "format": "csv"},
        timeout=70,
    )
    print(name, r.status_code, r.text[:150])
    pathlib.Path(name + ".csv").write_bytes(r.content)
import csv
from check4 import p, e

for name in ["tce", "kois"]:
    rows = list(csv.reader(open(name + ".csv")))[1:]
    close = [
        (k, per, epoch, round(abs((float(epoch) - e + p / 2) % p - p / 2), 4))
        for k, _, per, epoch, *rest in rows
        if abs(float(per) - p) < 0.001
    ]
    print(name, len(rows), close)
print(
    "published fits for system",
    sorted({row[1] for row in list(csv.reader(open("ps.csv")))[1:] if row[1]}),
)
