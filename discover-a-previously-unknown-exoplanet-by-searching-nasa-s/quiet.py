"""Select quiet multi-sector stars with no recent SPOC triggers."""

from hosts import urlmap, toi
from screen import rows, known, glob
import re, numpy as np, requests, pathlib, collections, time


def sample():
    urls = urlmap()
    skip = known | {r["ticid"] for f in glob.glob("tce[0-9]*.csv") for r in rows(f)}
    data = collections.defaultdict(list)
    paths = re.findall('href="([^"]+cdpp.csv)"', open("tce.html").read())
    for s in range(98, 110):
        path = next(p for p in paths if f"s{s:04d}-s{s:04d}-" in p)
        f = pathlib.Path("cd" + str(s))
        if not f.exists():
            r = requests.get("https://archive.stsci.edu" + path, timeout=60)
            r.raise_for_status()
            f.write_bytes(r.content)
            time.sleep(0.5)
        for r in rows(f):
            k = r["ticid"]
            if k in skip or len(urls[k]) < 4:
                continue
            try:
                mag, half, two, six = map(
                    float,
                    [
                        r[" tmag"],
                        r["rrmscdpp00p5"],
                        r["rrmscdpp02p0"],
                        r["rrmscdpp06p0"],
                    ],
                )
            except (KeyError, ValueError):
                continue
            if (
                7 < mag < 13
                and 10 < two < 450
                and 0.33 < six / two < 0.9
                and 0.35 < two / half < 0.68
            ):
                data[k].append((mag, two))
    results = []
    for k, v in data.items():
        if len(v) >= 4:
            mag, noise = np.median(v, axis=0)
            results.append((float(noise), k, mag))
    results.sort()
    print("possible targets", len(results))
    np.random.default_rng(82729).shuffle(results)
    selected = sorted(results[:480])
    out = pathlib.Path("batch.tsv")
    out.write_text(
        "".join(
            f"{k}\t{v:.2f}\t{mag:.3f}\t"
            + ",".join(u.split("/")[-1] for u in sorted(urls[k]))
            + "\n"
            for v, k, mag in selected
        )
    )


if __name__ == "__main__":
    sample()
