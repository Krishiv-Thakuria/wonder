"""New host sample. Reserve the earliest quarter chronologically in qualifying targets."""

from rapidhost import inputs, Path, stars
from companions import product
from collections import defaultdict
import sys

paths = defaultdict(list)
for f in Path(__file__).with_name("more61.txt").read_text().splitlines():
    paths[str(int(f.split("-")[2]))].append(f)


def split(row):
    k = row.split()[0]
    files = sorted(paths[k])
    n = len(files) // 4
    return files[n:], files[:n]


eligible = [r for r in stars[32:] if len(paths[r.split()[0]]) >= 10]
if __name__ == "__main__":
    print("fields", len(eligible), flush=True)
    for stage in [0, 1]:
        for r in sorted(
            eligible, key=lambda r: sum(not Path(f).exists() for f in split(r)[stage])
        ):
            for name in split(r)[stage]:
                if Path(name).exists():
                    continue
                try:
                    print(stage, product(name), flush=True)
                except OSError:
                    print("missing", name, flush=True)
