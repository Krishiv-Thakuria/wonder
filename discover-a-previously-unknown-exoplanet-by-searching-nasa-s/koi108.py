from pathlib import Path
import requests

for name, q in [
    (
        "koi108",
        "select kepid,kepoi_name,koi_period,koi_time0bk,koi_duration,koi_depth,koi_disposition from cumulative where kepid=9573539",
    ),
    (
        "tce108",
        "select kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,tce_depth from q1_q17_dr25_tce where kepid=9573539",
    ),
]:
    try:
        r = requests.get(
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
            params=dict(query=q, format="csv"),
            timeout=120,
        )
        print(r.status_code, r.text[:450], flush=True)
        if r.text.startswith("kepid"):
            Path(name + ".csv").write_bytes(r.content)
    except Exception as ex:
        print(str(ex)[:120])
