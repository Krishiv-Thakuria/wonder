from catalogs import *
import re, os


def run(p):
    k, u = p
    if not os.path.exists(k):
        r = requests.get("https://archive.stsci.edu" + u, timeout=45)
        if r.ok:
            open(k, "wb").write(r.content)
        else:
            print(k, r.status_code)


urls = re.findall('href="([^"]+tcestats.csv)"', open("tce.html").read())
with cf.ThreadPoolExecutor(4) as pool:
    list(
        pool.map(
            run,
            [(f"tce{i}.csv", u) for i, u in zip(range(109, 97, -1), urls)]
            + [
                (
                    f"lc{i}",
                    f"/missions/tess/download_scripts/sector/tesscurl_sector_{i}_lc.sh",
                )
                for i in range(109, 97, -1)
            ],
        )
    )
