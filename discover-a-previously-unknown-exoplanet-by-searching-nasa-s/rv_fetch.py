"""Download exactly the VizieR rows and Exoplanet Archive host aliases for this screen."""

import time, requests, pathlib, sys


def records(content):
    return {
        int(line.split(b"\t", 1)[0])
        for line in content.splitlines()
        if len(line.split(b"\t")) == 9
        and line.split(b"\t")[0].strip().isdigit()
        and line.split(b"\t")[-1].strip().isdigit()
    }


def retrieve(lo, hi, limit=3):
    dest = pathlib.Path(f"short{lo}.tsv")
    want = set(range(lo, hi + 1))
    found = records(dest.read_bytes()) if dest.exists() else set()
    if found == want:
        return
    if (
        found
        and min(found) == lo
        and max(found) < hi
        and len(found) == max(found) - lo + 1
    ):
        return retrieve(max(found) + 1, hi, limit)
    for run in range(limit):
        time.sleep(1 + run * 2)
        par = {
            "-source": "J/A+A/636/A74/rvbank",
            "-out": "recno,Name,BJD,DRVmlcnzp,e_DRVmlcnzp,RVdrsnzp,Halpha,BIS,Flag",
            "-out.max": str(5000 + run),
            "recno": f"{lo}..{hi}",
        }
        try:
            r = requests.get(
                "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv", params=par, timeout=35
            )
            r.raise_for_status()
            if records(r.content) == want:
                dest.write_bytes(r.content)
                return
        except requests.RequestException:
            pass
    if hi - lo > 700:
        mid = (hi + lo) // 2
        retrieve(lo, mid, 2)
        retrieve(mid + 1, hi, 2)
    else:
        print("Incomplete", lo, hi, flush=True)


if __name__ == "__main__":
    # Freeze the accessible rows in the initial run. Excluded gaps are documented.
    for start, end in [(1, 5645), (6235, 32542), (32976, 81291), (81970, 212562)]:
        i = start
        while i <= end:
            j = min(end, 4000 * ((i - 1) // 4000 + 1))
            retrieve(i, j)
            i = j + 1
    p = pathlib.Path("rvps.csv")
    if not p.exists():
        r = requests.get(
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+hostname,hd_name,hip_name,pl_name,pl_orbper,ra,dec+from+pscomppars&format=csv",
            timeout=90,
        )
        r.raise_for_status()
        p.write_bytes(r.content)
