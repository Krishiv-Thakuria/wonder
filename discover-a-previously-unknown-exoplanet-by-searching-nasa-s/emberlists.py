"""Collect public MIT lists of TESS 20-second targets. Exclude planned sectors."""

import re
import time
from hashlib import sha256
from pathlib import Path

import requests

from measure import write

root = Path("fastlists")
base = "https://tess.mit.edu/public/target_lists/"


def fetch(file, url):
    if not file.exists():
        for delay in (4, 20):
            time.sleep(delay)
            try:
                r = requests.get(url, timeout=60)
                r.raise_for_status()
                if file.name.endswith(".csv"):
                    assert b"TIC" in r.content[:2400]
                file.write_bytes(r.content)
                break
            except (requests.RequestException, AssertionError) as ex:
                print("retry", file, str(ex)[:90], flush=True)
    return file.read_bytes()


def gather():
    root.mkdir(exist_ok=True)
    data = fetch(Path("observed.html"), base + "target_lists.html").decode()
    names = re.findall('href="(20s/all_targets_20s_S([0-9]+)_v[0-9]+[.]csv)"', data)
    out = []
    for label, s in sorted(names, key=lambda z: int(z[1]), reverse=True):
        if not 27 <= int(s) <= 109:
            continue
        b = fetch(root / Path(label).name, base + label)
        out.append(
            dict(
                sector=int(s),
                path=label,
                sha256=sha256(b).hexdigest(),
                lines=len(b.splitlines()),
            )
        )
        if len(out) % 5 == 1:
            print(s, len(b.splitlines()), flush=True)
    write("emberlists.csv", out)
    print("lists", len(out))


if __name__ == "__main__":
    gather()
