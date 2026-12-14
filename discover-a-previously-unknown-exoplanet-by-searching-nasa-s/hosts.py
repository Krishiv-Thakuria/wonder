from fetch import fetch, cf, glob
from screen import rows
import collections

toi = collections.defaultdict(list)
for r in rows("toi.csv"):
    toi[r["TIC ID"]].append(r)


def urlmap():
    urls = collections.defaultdict(list)
    for f in sorted(glob.glob("lc[0-9]*")):
        for l in open(f):
            if l.startswith("curl"):
                url = l.split()[-1]
                urls[str(int(url.split("-s0")[1].split("-")[1]))].append(url)
    return urls


if __name__ == "__main__":
    urls = urlmap()
    keys = sorted(
        k
        for k in toi
        if len(urls[k]) >= 4
        and any(
            r["TFOPWG Disposition"] in ("PC", "CP", "KP")
            and 0 < float(r["Planet Radius (R_Earth)"] or 0) < 4
            for r in toi[k]
        )
    )
    print(len(keys), flush=True)
    open("hosts.txt", "w").write("\n".join(keys) + "\n")
    with cf.ThreadPoolExecutor(3) as pool:
        list(pool.map(fetch, [u for k in keys for u in urls[k]]))
