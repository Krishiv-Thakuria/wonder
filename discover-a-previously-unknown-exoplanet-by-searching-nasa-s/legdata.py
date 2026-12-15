"""Independent-instrument split of Rosenthal et al. (2021), Table 6.
Use only APF dates and formal errors when building the HIRES sample.
"""

import sys
import time
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

import numpy as np
import requests

from beatlist import read, write

ref = "689d49178f8cab5a0c8d5291035786423c530953"
root = "https://content.cld.iop.org/journals/0067-0049/255/1/8/1/apjsabe23c"
files = {
    "cls2.txt": (
        root + "t2_mrt.txt",
        "142b882e2e5231455c9d6712f17bf039ee33f59825403afc44f269f84859a8fa",
    ),
    "cls6.txt": (
        root + "t6_mrt.txt",
        "219c09882f4c84c098ff0edc57deea89298565dbc1c52a6a2ff16e37c477717e",
    ),
    "clsplanets.csv": (
        f"https://raw.githubusercontent.com/leerosenthalj/CLSI/{ref}/legacy_tables/planet_list.csv",
        "f620e66ff2da2fe961a92ee127f065a117a56dce4f9ec1bb8e7ef043efc639e8",
    ),
}


def fetch():
    for name, (url, digest) in files.items():
        f = Path(name)
        if not f.exists():
            r = requests.get(url, timeout=150)
            r.raise_for_status()
            assert sha256(r.content).hexdigest() == digest
            f.write_bytes(r.content)
            time.sleep(4)
        assert sha256(f.read_bytes()).hexdigest() == digest


def census():
    by = defaultdict(lambda: defaultdict(list))
    for s in Path("cls6.txt").read_text().splitlines():
        if not s[:6].strip().isdigit():
            continue
        name, inst = s[7:16].strip(), s[17:21].strip()
        if inst not in ("j", "apf") or not 0 < float(s[58:67]) < 20:
            continue
        d = int(float(s[33:47]) + 0.5)
        by[name, inst][d].append(s)
    stars = []
    for s in Path("cls2.txt").read_text().splitlines():
        if not s[:3].strip().isdigit():
            continue
        k = s[4:13].strip()
        j = by[k, "j"]
        if len(j) < 60:
            continue
        skip = {d + i for d in j for i in (-1, 0, 1)}
        a = by[k, "apf"]
        ok = sorted(set(a) - skip)
        if len(ok) < 35:
            continue
        by[k, "apf"] = {d: a[d] for d in ok}
        stars.append(
            dict(
                name=k,
                teff=s[14:20].strip(),
                radius=s[52:58].strip(),
                mass=s[65:70].strip(),
                n_j=len(j),
                n_apf=len(ok),
                excluded=len(a) - len(ok),
                start_j=min(j),
                end_j=max(j),
                start_apf=min(ok),
                end_apf=max(ok),
            )
        )
    assert len(stars) == 77
    return by, stars


def extract(inst):
    fetch()
    by, stars = census()
    names = {v["name"] for v in stars}
    assert len(names) == 77
    if inst == "j":
        write("legstars.csv", stars)
        rows = []
        for r in read("clsplanets.csv"):
            if r["hostname"] in names:
                rows.append(
                    dict(name=r["hostname"], status=r["status"], period=r["per"])
                )
        write("legprior.csv", rows)
    else:
        assert [str(s["name"]) for s in stars] == [
            v["name"] for v in read("legstars.csv")
        ]
    rows = []
    for v in stars:
        k = v["name"]
        for d, z in sorted(by[k, inst].items()):
            t = np.array([float(s[33:47]) for s in z])
            rv = np.array([float(s[48:57]) for s in z])
            err = np.array([float(s[58:67]) for s in z])
            act = [float(s[68:77]) for s in z if s[68:77].strip()]
            w = 1 / err**2
            rows.append(
                dict(
                    name=k,
                    day=d,
                    n=len(z),
                    t=np.average(t, weights=w) - 2455000,
                    rv=np.average(rv, weights=w),
                    err=w.sum() ** -0.5,
                    activity=np.median(act) if act else "",
                )
            )
    print(inst, len(rows), sum(r["n"] for r in rows), len(stars))
    write("leg" + inst + ".csv", rows)


if __name__ == "__main__":
    extract("apf" if "--test" in sys.argv else "j")
