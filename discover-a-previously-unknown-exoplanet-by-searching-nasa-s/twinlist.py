"""Select detached compact M pairs for a fresh search. No light curve inputs."""

from pathlib import Path
import hashlib, requests, sys
import files109
from compact109 import base, collect, cache, read, write, sector
from collections import Counter

tables = {
    "mrt": (
        "1006/1/112/revision1/apjae82f4t1_mrt",
        "683a8dcd2657be09994c4fdeb8ae4aa9574d032733717888185a1e400dfaffe4",
    ),
    "tbl2": (
        "996/1/82/revision1/apjae0c0ft2_mrt",
        "79bb0a42db986aa548e212461ed8fbe20716ef5e337287b3493e32dc00543d0b",
    ),
    "tbl3": (
        "996/1/82/revision1/apjae0c0ft3_mrt",
        "8d19a1e094b52c7d9d44758b7f41508a0a7a255eecc16b8b42c7c3d72d94c6d8",
    ),
}


def table(k):
    suffix, digest = tables[k]
    path = Path(k + ".txt")
    if not path.exists():
        r = requests.get(
            "https://content.cld.iop.org/journals/0004-637X/" + suffix + ".txt",
            timeout=100,
        )
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == digest
        path.write_bytes(r.content)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    a = [r for r in path.read_text().splitlines() if r[:9].strip().isdigit()]
    n = Counter(r[:9].strip() for r in a)
    return {r[:9].strip(): r for r in a if n[r[:9].strip()] == 1}


def select():
    if len(sys.argv) > 2:
        files109.root = Path(sys.argv[2])
    meta = table("mrt")
    orb = table("tbl2")
    body = table("tbl3")
    stars = files109.catalog(select=meta)
    skip = {r["tic"] for r in read(base / "emberpool.csv")} | {"199574208"}
    rows = []
    for k, files in stars.items():
        if k in skip or k not in orb or k not in body or len(files) < 4:
            continue
        p, e, a, b, h, u, v, ec, te = map(float, orb[k].split()[1:])
        if not (
            0.7 < p < 6
            and abs(h - 0.5) < 0.01
            and max(u, v) < 0.13 * p
            and min(a, b) > 0.01
            and meta[k][102:107].strip() == "False"
        ):
            continue
        radii = [float(body[k][i : i + 6]) for i in (18, 25)]
        masses = [float(body[k][i : i + 6]) for i in (60, 67)]
        if min(radii + masses) < 0.05:
            continue
        held = files[1::3]
        if len(held) < 2:
            held.append(files[-1])
        assert len(set(held)) == len(held)
        train = [f for f in files if f not in held]
        rows.append(
            dict(
                tic=k,
                tmag=float(meta[k][61:68]),
                p=p,
                e=e,
                phase=h,
                dep1=a,
                dep2=b,
                d1=u,
                d2=v,
                ra=radii[0],
                rb=radii[1],
                ma=masses[0],
                mb=masses[1],
                train=" ".join(train),
                test=" ".join(held),
            )
        )
    rows.sort(
        key=lambda r: (
            float(r["tmag"])
            + 5 * __import__("math").log10(r["ra"])
            - 1.25 * __import__("math").log10(len(r["train"].split()))
        )
    )
    print(len(meta), len(stars), len(rows))
    for r in rows:
        print(
            r["tic"],
            r["p"],
            len(r["train"].split()),
            len(r["test"].split()),
            r["ra"],
            r["ma"],
        )
    write("twinlist.csv", rows)


def download(mode):
    assert mode in ("train", "test")
    if mode == "test":
        assert (base / "twinpred.csv").is_file()
    cache.mkdir(exist_ok=True)
    out = []
    for r in read(base / "twinlist.csv"):
        for f in r[mode].split():
            sha, n = collect(f)
            out.append(dict(tic=r["tic"], name=f, sector=sector(f), n=n, sha=sha))
            print(len(out), r["tic"], sector(f), n, flush=True)
    write("twin_" + mode + ".csv", out)


if __name__ == "__main__":
    if sys.argv[1] == "select":
        select()
    else:
        download(sys.argv[1])
