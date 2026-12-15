"""Read only named ASCII timing tables from a verified public NANOGrav release.
No archive paths are written or used for local filenames.
"""

import re
import sys
import tarfile
from collections import defaultdict
from hashlib import sha256
from io import BytesIO

import numpy as np

from beatlist import write
from pulsefetch import path, verify


def readall():
    obs = {}
    params = defaultdict(list)
    with tarfile.open(path, "r|gz") as stream:
        for f in stream:
            if not f.isfile():
                continue
            name = f.name.split("/")[1:]
            if (
                len(name) == 3
                and name[:2] == ["narrowband", "par"]
                and name[2].endswith(".par")
            ):
                assert f.size < 2e6
                d = {}
                for l in (
                    stream.extractfile(f)
                    .read()
                    .decode("ascii", errors="replace")
                    .splitlines()
                ):
                    tokens = l.split()
                    if len(tokens) >= 2 and tokens[0] in [
                        "PSR",
                        "BINARY",
                        "PB",
                        "FB0",
                        "F0",
                    ]:
                        d[tokens[0]] = tokens[1]
                if "PSR" in d:
                    params[d["PSR"]].append(d)
            if len(name) != 2 or name[0] != "residuals":
                continue
            k = re.fullmatch(
                r"([A-Z][0-9]+[+-][0-9]+[A-Z]?)_NG15yr_nb.avg.res", name[1]
            )
            if not k:
                continue
            assert f.size < 10e6
            b = stream.extractfile(f).read()
            x = np.loadtxt(BytesIO(b))
            assert x.shape[1] in (4, 5) and np.isfinite(x).all()
            assert k[1] not in obs
            obs[k[1]] = (x[x[:, 0].argsort(kind="stable")], sha256(b).hexdigest())
    assert len(obs) == 68, len(obs)
    return obs, params


def orbit(pars):
    periods = []
    for d in pars:
        if "PB" in d:
            periods.append(float(d["PB"].replace("D", "e")))
        elif "FB0" in d:
            periods.append(1 / (86400 * float(d["FB0"].replace("D", "e"))))
        elif "BINARY" in d:
            raise ValueError(d["PSR"])
    if not periods:
        return 0.0
    assert max(periods) / min(periods) < 1.001
    return periods[0]


def build(held=False):
    verify()
    obs, pars = readall()
    rows = []
    overview = []
    for k, (x, digest) in sorted(obs.items()):
        if k not in pars:
            print("unmatched", k)
            continue
        t, f, y, err = x[:, 0], x[:, 1], x[:, 2], x[:, -1]
        red = x.shape[1] == 5
        z = x[:, 3] if red else y
        assert np.all(err > 0) and min(t) > 50000 and max(t) < 62000
        days = np.floor(t + 0.5).astype(int)
        split = int(np.floor(days.min() + 0.68 * np.ptp(days)))
        train = days < split
        stats = dict(
            name=k,
            period=orbit(pars[k]),
            red=int(red),
            channels=len(x),
            sha256=digest,
            split=split,
            start=min(t),
            end=max(t),
        )
        for flag, m in [("early", train), ("late", ~train)]:
            stats.update(
                {
                    flag + "_rows": sum(m),
                    flag + "_days": len(set(days[m])),
                    flag + "_span": np.ptp(t[m]),
                    flag + "_bands": len(set((f[m] > 1000).astype(int))),
                }
            )
        overview.append(stats)
        for j in np.flatnonzero(~train if held else train):
            rows.append(
                dict(
                    name=k,
                    t=t[j] - 56000,
                    mhz=f[j],
                    delay=y[j],
                    whitened=z[j],
                    err=err[j],
                )
            )
    print(
        len(overview),
        "pulsars",
        sum(r["red"] for r in overview),
        "with red noise",
        sum(r["period"] > 0 for r in overview),
        "binaries",
        len(rows),
        "rows",
    )
    assert len(overview) == 68
    write("pulseinfo.csv", overview)
    write("pulselate.csv" if held else "pulseearly.csv", rows)


if __name__ == "__main__":
    build("--test" in sys.argv)
