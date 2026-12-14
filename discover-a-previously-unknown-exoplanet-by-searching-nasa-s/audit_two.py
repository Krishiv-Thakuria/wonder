"""Verify the multi-mission sample and separation from the other two-minute experiment."""

from pathlib import Path
import csv, collections


def read(file):
    with Path(__file__).with_name(file).open() as src:
        return list(csv.DictReader(src))


def check():
    prior = read("sample109.csv")
    hosts = read("twohosts.csv")
    assert (
        len({r["tic"] for r in hosts})
        == len({r["epic"] for r in hosts})
        == len(hosts)
        == 126
    )
    assert not ({r["tic"] for r in prior} & {r["tic"] for r in hosts})
    earlier = {
        r.split()[0]
        for name in ("batch.tsv", "hosts.txt", "additional.tsv")
        for r in Path(__file__).with_name(name).read_text().splitlines()
        if r.strip()
    }
    assert not earlier.intersection(r["tic"] for r in hosts)
    k2, tess = set(), set()
    for r in hosts:
        cc = r["campaigns"].split()
        names = r["tess"].split()
        assert 2 <= len(cc) == len(set(cc)) and set(cc) <= set("5 6 16 17 18".split())
        assert 2 <= len(names) == len(set(name.split("-")[1] for name in names))
        assert all(str(int(name.split("-")[2])) == r["tic"] for name in names)
        assert 0.12 < float(r["radius"]) < 1.65 and 0 < float(r["tmag"]) < 15.2
        assert r["masks"] and r["periods"]
        k2.update((r["epic"], c) for c in cc)
        tess.update(names)
    assert (len(k2), len(tess)) == (284, 540)
    print(
        len(hosts),
        "unique hosts,",
        len(k2),
        "K2,",
        len(tess),
        "TESS,",
        sum(int(r["n_known"]) >= 2 for r in hosts),
        "with multiple catalog entries",
    )
    print(collections.Counter(r["campaigns"] for r in hosts))


if __name__ == "__main__":
    check()
