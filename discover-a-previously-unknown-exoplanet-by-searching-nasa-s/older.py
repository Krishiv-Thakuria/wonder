"""Build an independent archive index for held-out follow-up."""

from pathlib import Path
import requests, time, sys
from fetch import fetch


def index():
    keys = {l.split()[0] for l in Path(sys.argv[1]).read_text().splitlines()}
    for s in range(1, 98):
        out = Path("old%d.tsv" % s)
        if out.exists():
            continue
        try:
            time.sleep(1)
            r = requests.get(
                f"https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh",
                timeout=45,
            )
            r.raise_for_status()
            urls = [
                l.split()[-1]
                for l in r.text.splitlines()
                if l.startswith("curl") and "-s0" in l
            ]
            if not urls:
                raise ValueError(s)
            names = [
                u.split("/")[-1]
                for u in urls
                if str(int(u.split("-s0")[1].split("-")[1])) in keys
            ]
            out.write_text("".join(n + "\n" for n in names))
            print(s, len(names), flush=True)
        except Exception as ex:
            print(ex, flush=True)


def retrieve(ids):
    for path in sorted(Path(".").glob("old[0-9]*.tsv")):
        for name in path.read_text().splitlines():
            if str(int(name.split("-")[2])) in ids:
                print(name, flush=True)
                if not Path(name).exists():
                    time.sleep(0.7)
                    fetch(
                        "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/"
                        + name
                    )


if __name__ == "__main__":
    if sys.argv[1].endswith(".tsv"):
        index()
    else:
        retrieve(sys.argv[1:])
