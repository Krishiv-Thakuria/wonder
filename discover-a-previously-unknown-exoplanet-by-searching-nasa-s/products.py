"""Retrieve the original selection even if the live catalogs change."""

from fetch import fetch
import concurrent.futures as cf
from pathlib import Path
import hashlib, sys


def retrieve(line):
    name, digest = line.split()
    fetch(
        "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:TESS/product/" + name
    )
    if hashlib.sha256(Path(name).read_bytes()).hexdigest() != digest:
        raise ValueError(name)


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(3) as pool:
        list(
            pool.map(
                retrieve,
                Path(sys.argv[1] if len(sys.argv) > 1 else "products.txt")
                .read_text()
                .splitlines(),
            )
        )
