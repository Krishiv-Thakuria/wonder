"""Identify all ordinary and special Kepler apertures near 16 Cyg A by sky position."""

import json
import sys
from hashlib import sha256

from beatfetch import Path, cloud_location, fits, get, np, read, requests, stamps, write


def lookup():
    f = Path("mastcyg.json")
    if not f.exists():
        request = {
            "service": "Mast.Caom.Cone",
            "params": {"ra": 295.4538, "dec": 50.525, "radius": 0.025},
            "format": "json",
            "pagesize": 5000,
            "page": 1,
        }
        resp = requests.post(
            "https://mast.stsci.edu/api/v0/invoke",
            data={"request": json.dumps(request)},
            timeout=180,
        )
        resp.raise_for_status()
        assert resp.json()["status"] == "COMPLETE"
        f.write_bytes(resp.content)
    rows = []
    for r in json.loads(f.read_text())["data"]:
        if r["obs_collection"] != "Kepler" or "_lc_Q" not in r["obs_id"]:
            continue
        if (
            np.hypot((r["s_ra"] - 295.453979) * 0.636, r["s_dec"] - 50.525066) * 3600
            > 1.0
        ):
            continue
        k = r["obs_id"][4:13]
        assert k.isdigit()
        for q, flag in enumerate(r["obs_id"].split("_Q")[-1]):
            if flag == "1":
                rows.append(
                    dict(
                        quarter=q,
                        kic=k,
                        ra=r["s_ra"],
                        dec=r["s_dec"],
                        proposal=r["proposal_id"],
                        name="kplr" + k + "-" + stamps[q] + "_llc.fits",
                    )
                )
    rows.sort(key=lambda v: (v["quarter"], v["kic"]))
    assert len(rows) == 26
    write("cygmatch.csv", rows)
    print(len(rows), len(set(r["quarter"] for r in rows)))


def collect():
    index = []
    with requests.Session() as s:
        for v in read("cygmatch.csv"):
            f = Path(v["name"])
            if not f.exists():
                root, _ = cloud_location(v["kic"])
                data = get(s, root + f.name)
                assert data.startswith(b"SIMPLE")
                f.write_bytes(data)
            with fits.open(f, memmap=False) as h:
                hd = h[0].header
                assert hd["KEPLERID"] == int(v["kic"]) and hd["QUARTER"] == int(
                    v["quarter"]
                )
                a = h[1].data
                y = a["SAP_FLUX"]
                ok = np.isfinite(y) & (a["SAP_QUALITY"] == 0)
                n = int(sum(ok))
                r = dict(
                    **v,
                    n=n,
                    median=np.median(y[ok]) if n else 0,
                    pdc=sum(ok & np.isfinite(a["PDCSAP_FLUX"])),
                    pixels=h[1].header.get("NPIXSAP", ""),
                    sha=sha256(f.read_bytes()).hexdigest(),
                )
                index.append(r)
                print(
                    v["quarter"],
                    v["kic"],
                    r["n"],
                    r["pdc"],
                    r["median"],
                    r["pixels"],
                    flush=True,
                )
    write("cygfiles.csv", index)


if __name__ == "__main__":
    if "--select" in sys.argv:
        lookup()
    else:
        collect()
