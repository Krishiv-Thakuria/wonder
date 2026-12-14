"""Compare potential harmonic contaminants with the actual pointing and event dates."""

from pathlib import Path
from match_clocks import table, write
import requests, json, time

targets = {"1438": "229650439", "6257": "237204346"}


def locations(keys):
    path = Path("tic_ephem.json")
    if not path.exists():
        payload = {
            "service": "Mast.Catalogs.Filtered.Tic",
            "params": {
                "columns": "ID,ra,dec,Tmag",
                "filters": [{"paramName": "ID", "values": sorted(keys)}],
            },
            "format": "json",
            "pagesize": 100,
            "page": 1,
        }
        r = requests.post(
            "https://mast.stsci.edu/api/v0/invoke",
            data={"request": json.dumps(payload)},
            timeout=60,
        )
        r.raise_for_status()
        assert r.json().get("data")
        path.write_bytes(r.content)
    data = {str(v["ID"]): v for v in json.loads(path.read_text())["data"]}
    assert set(data) == keys
    return data


def coverage(data):
    out = []
    for k, v in sorted(data.items()):
        file = Path("foot_" + k + ".json")
        if not file.exists():
            time.sleep(4)
            r = requests.get(
                "https://mast.stsci.edu/tesscut/api/v0.1/sector",
                params={"ra": round(v["ra"], 6), "dec": round(v["dec"], 6)},
                timeout=60,
            )
            r.raise_for_status()
            assert "results" in r.json()
            file.write_bytes(r.content)
        for a in json.loads(file.read_text())["results"]:
            if int(a["sector"]) > 86:
                continue
            out.append(
                dict(
                    tic=k,
                    ra=v["ra"],
                    dec=v["dec"],
                    tmag=v["Tmag"],
                    sector=int(a["sector"]),
                    camera=int(a["camera"]),
                    ccd=int(a["ccd"]),
                )
            )
        print(k, len(out), flush=True)
    write("foot_clocks.csv", out)


def run():
    keys = set(targets.values()) | {
        r["tic"] for r in table("matched_clocks.csv") if int(r["compatible"])
    }
    coverage(locations(keys))


if __name__ == "__main__":
    run()
