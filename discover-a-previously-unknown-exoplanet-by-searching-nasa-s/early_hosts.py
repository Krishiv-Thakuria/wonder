"""Build and retrieve early two-minute files for the companion screen."""

from pathlib import Path
import requests, sys, time
from companions import product

base = Path(__file__).parent


def index():
    keys = {r.split()[0] for r in (base / "additional.tsv").read_text().splitlines()}
    files = []
    for s in range(14, 70):
        cache = Path(f"early{s}.txt")
        if not cache.exists():
            time.sleep(3)
            url = f"https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh"
            r = requests.get(url, timeout=180)
            r.raise_for_status()
            assert "curl" in r.text
            names = [
                line.split()[-1].split("/")[-1]
                for line in r.text.splitlines()
                if line.startswith("curl")
            ]
            cache.write_text(
                "".join(f + "\n" for f in names if str(int(f.split("-")[2])) in keys)
            )
        files.extend(cache.read_text().splitlines())
        print(s, len(files), flush=True)
    Path("early_files.txt").write_text("".join(f + "\n" for f in files))


def retrieve(keys):
    names = [
        n
        for n in (base / "host32files.txt").read_text().splitlines()
        if str(int(n.split("-")[2])) in keys
    ]
    for name in sorted(names, reverse=True):
        if Path(name).exists():
            continue
        try:
            print(product(name), flush=True)
        except OSError:
            print("missing", name, flush=True)

    missing = [n for n in names if not Path(n).exists()]
    if missing:
        raise ValueError(missing)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        index()
    else:
        retrieve(set(sys.argv[1:]))
