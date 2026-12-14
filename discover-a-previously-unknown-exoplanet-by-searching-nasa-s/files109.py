"""Read names of light curves in the public MAST sector manifests. Never execute downloaded code."""

from pathlib import Path
from collections import defaultdict
import gzip, re, time, requests, sys

pattern = re.compile(
    rb"(?<![a-zA-Z0-9])tess[0-9]+-s([0-9]{4})-([0-9]{16})-[0-9]+-s_lc\.fits"
)
root = Path("names109")


def collect(s):
    file = root / f"{s}.txt.gz"
    if file.exists():
        return
    local = Path(f"lc{s}")
    if local.exists():
        data = local.read_bytes()
    else:
        time.sleep(4)
        url = f"https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh"
        r = requests.get(url, timeout=120)
        r.raise_for_status()
        data = r.content
    names = sorted(
        set(m.group().decode() for m in pattern.finditer(data) if int(m[1]) == s)
    )
    assert 3000 < len(names) < 30000, (s, len(names))
    assert len({n.split("-")[2] for n in names}) == len(names)
    file.write_bytes(gzip.compress(("\n".join(names) + "\n").encode()))
    print(s, len(names), flush=True)


def catalog(which=range(1, 110), select=None):
    files = defaultdict(list)
    for s in which:
        for n in gzip.open(root / f"{s}.txt.gz", "rt"):
            k = str(int(n.split("-")[2]))
            if select is None or k in select:
                files[k].append(n.strip())
    return files


if __name__ == "__main__":
    root.mkdir(exist_ok=True)
    for s in [int(v) for v in sys.argv[1:]] or range(109, 0, -1):
        try:
            collect(s)
        except (requests.RequestException, AssertionError) as e:
            print("retry", s, str(e)[:120], flush=True)
