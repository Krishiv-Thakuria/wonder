"""Identify a separate comparison sample of small-planet hosts in sectors 70 through 96."""

from pathlib import Path
import requests, re, csv, time, collections

here = Path(__file__).parent


def index():
    excluded = set((here / "hosts.txt").read_text().split())
    candidates = collections.defaultdict(list)
    for r in csv.DictReader(open("toi.csv")):
        candidates[r["TIC ID"]].append(r)
    keep = {}
    for k, items in candidates.items():
        if k in excluded:
            continue
        for r in items:
            try:
                eligible = (
                    r["TFOPWG Disposition"] in ("PC", "CP", "KP")
                    and 0 < float(r["Planet Radius (R_Earth)"]) < 4
                    and float(r["TESS Mag"]) < 12
                )
            except ValueError:
                continue
            if (
                eligible
                and sum(70 <= int(s) <= 96 for s in re.findall("[0-9]+", r["Sectors"]))
                >= 4
            ):
                keep[k] = items
                break
    products = collections.defaultdict(list)
    for s in range(70, 97):
        file = Path(f"lc{s}")
        if not file.exists():
            time.sleep(2)
            url = f"https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh"
            r = requests.get(url, timeout=120)
            r.raise_for_status()
            if "curl" not in r.text:
                raise ValueError(s)
            file.write_bytes(r.content)
        for line in file.read_text().splitlines():
            if not line.startswith("curl"):
                continue
            name = line.split()[-1].split("/")[-1]
            k = str(int(name.split("-")[2]))
            if k in keep:
                products[k].append(name)
        print(s, len(products), flush=True)
    with open("additional.tsv", "w") as f:
        for k, v in sorted(
            products.items(), key=lambda pair: (-len(pair[1]), int(pair[0]))
        ):
            if len(v) < 4:
                continue
            ephem = []
            for r in keep[k]:
                if float(r["Period (days)"] or 0) > 0:
                    ephem.append(
                        ",".join(
                            [
                                r["Period (days)"],
                                r["Epoch (BJD)"] or "2457000",
                                r["Duration (hours)"] or "3",
                            ]
                        )
                    )
            if ephem:
                print(k, "|".join(ephem), ",".join(v), sep="\t", file=f)


if __name__ == "__main__":
    index()
