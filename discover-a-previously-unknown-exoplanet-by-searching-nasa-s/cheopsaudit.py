"""Recompute the CHEOPS scores and 8192 paired controls from the event archive."""

import hashlib, gzip, csv
from collections import defaultdict, Counter
import numpy as np
from pathlib import Path


def read(name):
    with (gzip.open if name.endswith(".gz") else open)(name, "rt") as stream:
        return list(csv.DictReader(stream))


def check():
    assert (
        hashlib.sha256(Path("cheopsplan.csv").read_bytes()).hexdigest()
        == "7b69eb1bec7db8796e2b944f19152dc1e2c6faacdf4835da097587b0c000e904"
    )
    plan = {r["id"]: r for r in read("cheopsplan.csv") if int(r["centers"]) >= 3}
    fields = {r["tic"] for r in plan.values()}
    v = {r["file_key"]: r for r in read("cheopsvisits.csv") if r["tic"] in fields}
    files = {r["file_key"]: r for r in read("cheopsfiles.csv")}
    assert len(v) == 130 and files.keys() <= v.keys()
    print(
        "visits",
        len(files),
        "exposures",
        sum(int(r["n"]) for r in files.values()),
        "event=0",
        sum(int(r["clean"]) for r in files.values()),
    )
    newest = {}
    for key in sorted(v):
        newest[key.rsplit("_V", 1)[0]] = key
    assert len(newest) == 93
    allowed = set(newest.values())
    print(
        "independent visits",
        len(allowed),
        "retrieved",
        len(allowed & files.keys()),
        "samples",
        sum(int(files[k]["n"]) for k in allowed & files.keys()),
        "event=0",
        sum(int(files[k]["clean"]) for k in allowed & files.keys()),
    )
    g = defaultdict(list)
    for r in read("cheopsgrid.csv.gz"):
        g[r["grid"]].append(
            [float(r[k]) for k in ("tick", "line", "roll", "line_err", "roll_err")]
        )
    a = defaultdict(list)
    ids = {}
    for r in read("cheopsevents.csv"):
        h = plan[r["id"]]
        k = r["file_key"]
        assert k in allowed and k in files and v[k]["tic"] == h["tic"]
        u = float(h["period"]) * int(r["cycle"]) + float(h["epoch"])
        assert u == float(r["mid"]) and float(
            v[k]["bjd_start"]
        ) <= u + 2457000 <= float(v[k]["bjd_end"])
        assert min(int(r[b]) for b in ("left", "center", "right")) >= 6
        m = r["grid"]
        assert ids.setdefault(m, (k, h["width"])) == (k, h["width"])
        grid = np.array(g[m])
        assert (
            len(grid) == int(r["alternatives"]) >= 12
            and (np.diff(grid[:, 0]) > 0).all()
        )
        x = grid[:, 1:3]
        mu = np.percentile(x, 50, axis=0)
        scale = np.maximum(
            1.4826 * np.median(np.abs(x - mu), axis=0), np.median(grid[:, 3:], 0)
        )
        assert np.min(scale) > 0
        depths = np.array([float(r["line"]), float(r["roll"])])
        seed = int.from_bytes(
            hashlib.sha256(b"wonder-ch1 " + k.encode()).digest()[:8], "big"
        )
        alt = x[(np.random.default_rng(seed).random(8192) * len(x)).astype(int)]
        z = np.maximum(
            -5, np.minimum(5, int(h["sign"]) * (np.vstack([depths, alt]) - mu) / scale)
        )
        np.testing.assert_allclose(
            z[0], list(map(float, (r["z1"], r["z2"]))), atol=1e-10
        )
        a[h["id"]].append((k, r["cycle"], z))
    rows = read("cheopstest.csv")
    assert len(rows) == len(plan) == len(set(r["id"] for r in rows)) == 41
    allmax = np.full(8192, -np.inf)
    for r in rows:
        b = a[r["id"]]
        n = len(b)
        assert all(r[k] == u for k, u in plan[r["id"]].items())
        assert n == int(r["usable"]) == len({e[1] for e in b}) == len({e[0] for e in b})
        z = np.array([e[2] for e in b]).reshape(n, 8193, 2)
        tot = np.sum(z, axis=0) / max(1, n) ** 0.5
        s = np.min(tot, axis=1)
        drop = (
            min(np.sort(z[:, 0, :], axis=0)[:-1].sum(0)) / (n - 1) ** 0.5
            if n >= 2
            else 0
        )
        assert int(r["positive"]) == sum((z[:, 0, :] > 0).all(axis=1))
        np.testing.assert_allclose(
            [*tot[0], s[0], drop],
            [float(r[k]) for k in ("line", "roll", "weak", "drop")],
            atol=1e-10,
        )
        assert int(r["own"]) == sum(s[1:] >= s[0])
        if n >= 3:
            allmax = np.maximum(allmax, s[1:])
    np.testing.assert_allclose(
        allmax, [float(r["maximum"]) for r in read("cheopsmax.csv")], atol=1e-10
    )
    for r in rows:
        n = sum(allmax >= float(r["weak"]))
        basic = (
            int(r["positive"]) >= 3
            and float(r["weak"]) >= 3.5
            and float(r["drop"]) >= 2
        )
        assert (n, basic, basic and n <= 408) == tuple(
            int(r[k]) for k in ("higher", "basic", "passed")
        )
    print(
        "clocks",
        len(rows),
        "events",
        sum(map(len, a.values())),
        "grids",
        len(g),
        "rows",
        sum(map(len, g.values())),
        "PASS",
        sum(int(r["passed"]) for r in rows),
    )
    print("exceedance 95% quantile", np.percentile(allmax, 95))
    for k in sorted(fields):
        grp = [r for r in rows if r["tic"] == k]
        print(
            next(w["obj_id_catname"] for w in v.values() if w["tic"] == k),
            len(grp),
            sorted(Counter(int(r["usable"]) for r in grp).items()),
        )
    for r in sorted(
        (r for r in rows if int(r["usable"]) >= 3), key=lambda r: -float(r["weak"])
    ):
        print(
            r["id"],
            r["tic"],
            r["sign"],
            r["usable"],
            r["positive"],
            round(float(r["weak"]), 3),
            r["higher"],
        )


if __name__ == "__main__":
    check()
