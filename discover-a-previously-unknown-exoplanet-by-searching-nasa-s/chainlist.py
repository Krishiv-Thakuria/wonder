"""Predict middle and edge periods from pairs of transiting Kepler neighbors."""

import hashlib
import sys
from collections import defaultdict
from itertools import product
from pathlib import Path

import requests

from beatlist import write

url = "https://content.cld.iop.org/journals/2632-3338/5/6/152/revision3/psjad0e6et1_mrt.txt"
digest = "1fe1360313268ee305dead10cffbf79e1ebf18a76b0032e64e11870fe3af0521"


def catalog():
    p = Path("lissauer.txt")
    if not p.exists() and "--fetch" in sys.argv:
        r = requests.get(url, timeout=150)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == digest
        p.write_bytes(r.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == digest
    by = defaultdict(list)
    for line in p.read_text().splitlines():
        if len(line) != 719:
            continue
        k = line[:8].strip()
        q = dict(
            kic=k,
            koi=line[9:16].strip(),
            name=line[17:31].strip(),
            p=float(line[32:46]),
            t=float(line[58:69]) + 67,
            depth=float(line[194:202]),
            dur=float(line[212:222]),
            status=line[547:551],
            kmag=float(line[429:442].strip() or "nan"),
            rho=float(line[443:451]),
            r=float(line[479:485]),
            m=float(line[499:503]),
            teff=int(line[468:473]),
            ttv=line[179:183],
        )
        by[k].append(q)
    assert sum(map(len, by.values())) == 9693
    return {k: sorted(v, key=lambda r: r["p"]) for k, v in by.items()}


def triplets(a, b, slot, cut=0.04):
    # a and b are the known periods in ascending order.
    for j, k in product(range(2, 6), repeat=2):
        na, nb = 1 / a, 1 / b
        if slot == "middle":
            f = ((j - 1) * na + k * nb) / (j + k - 1)
            freq = na, f, nb
        elif slot == "inner":
            f = ((j + k - 1) * na - k * nb) / (j - 1)
            freq = f, na, nb
        else:
            assert slot == "outer"
            f = ((j + k - 1) * nb - (j - 1) * na) / k
            freq = na, nb, f
        if min(freq) <= 0 or not freq[0] > freq[1] > freq[2]:
            continue
        r1 = freq[0] / freq[1]
        r2 = freq[1] / freq[2]
        d1 = r1 * (j - 1) / j - 1
        d2 = r2 * (k - 1) / k - 1
        if max(abs(d1), abs(d2)) > cut:
            continue
        yield dict(slot=slot, j=j, k=k, pred=1 / f, d1=d1, d2=d2)


def trusted(rows):
    return [r for r in rows if r["status"][0] == "P" and r["p"] > 0]


def hidden(by):
    out = []
    for star, rows in by.items():
        known = trusted(rows)
        for x, y, z in zip(known, known[1:], known[2:]):
            for a, b, target, slot in [
                (x, z, y, "middle"),
                (x, y, z, "outer"),
                (y, z, x, "inner"),
            ]:
                guesses = list(triplets(a["p"], b["p"], slot))
                if not guesses:
                    continue
                t = target["p"]
                m = min(guesses, key=lambda u: abs(u["pred"] / t - 1))
                out.append(
                    dict(
                        kic=star,
                        koi=target["koi"],
                        planet=target["name"],
                        a=a["p"],
                        b=b["p"],
                        true=t,
                        n=len(guesses),
                        **m,
                        delta=m["pred"] / t - 1,
                    )
                )
    return out


def nextslot(by):
    for star, rows in by.items():
        known = trusted(rows)
        for i, (x, y) in enumerate(zip(known, known[1:])):
            for slot, flag in [
                ("middle", True),
                ("inner", i == 0),
                ("outer", i == len(known) - 2),
            ]:
                if not flag:
                    continue
                for q in triplets(x["p"], y["p"], slot):
                    yield dict(
                        kic=star,
                        nplanet=len(known),
                        kmag=x["kmag"],
                        r=x["r"],
                        rho=x["rho"],
                        a=x["p"],
                        b=y["p"],
                        aname=x["koi"],
                        bname=y["koi"],
                        **q,
                    )


if __name__ == "__main__":
    by = catalog()
    ref = hidden(by)
    print(
        "all consecutive triples", sum(max(0, len(trusted(b)) - 2) for b in by.values())
    )
    write("chainhidden.csv", ref)
    pool = list(nextslot(by))
    write("chainslots.csv", pool)
    for s in ["middle", "inner", "outer"]:
        x = [v for v in ref if v["slot"] == s]
        p = [v for v in pool if v["slot"] == s]
        print(
            s,
            len(x),
            "guesses",
            sum(v["n"] for v in x),
            "hits",
            [
                (h, sum(abs(v["delta"]) < h for v in x))
                for h in [1e-4, 1e-3, 0.005, 0.01]
            ],
            "open",
            len(p),
            len(set(v["kic"] for v in p)),
        )
        print(
            [
                (v["planet"] or v["koi"], round(v["delta"] * 1e6))
                for v in sorted(x, key=lambda u: abs(u["delta"]))[:10]
            ]
        )
