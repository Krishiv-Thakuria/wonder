"""Retrospective, no held dates. Always run in a fresh directory."""

from extended import eligible, split, Path
from broadgrid import run, combine, ProcessPoolExecutor
import unbinned32


def work(r):
    a, b = split(r)
    run(r, (b, [], a))
    unbinned32.one(r, a + b)


if __name__ == "__main__":
    for folder in ["broadgrid", "retest"]:
        Path(folder).mkdir(exist_ok=True)
    with ProcessPoolExecutor(2) as pool:
        list(pool.map(work, eligible))
    combine("grid54.csv")
    unbinned32.combine("retest54.csv")
