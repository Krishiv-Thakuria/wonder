"""Check full-baseline and local timing proximity to TESS pipeline triggers."""

import csv
import math
import sys
from hashlib import sha256
from io import StringIO

from identify109 import close, read
from triggers109 import base, get, write


def extract():
    hosts = {r["tic"] for r in read(base / "planestars.csv")}
    out = []
    ref = read(base / "ledger109.csv")
    assert len(ref) == 134
    for item in ref:
        f = item["file"]
        data = get(f)
        assert sha256(data).hexdigest() == item["sha"], f
        tab = csv.DictReader(
            x for x in StringIO(data.decode("utf-8-sig")) if not x.startswith("#")
        )
        n = 0
        for r in tab:
            n += 1
            if r["ticid"] in hosts:
                out.append(
                    dict(
                        file=f,
                        tic=r["ticid"],
                        id=r["tceid"],
                        period=r["tce_period"],
                        epoch=r["tce_time0bt"],
                        hours=r["tce_duration"],
                        depth=r["tce_depth"],
                        snr=r["tce_model_snr"],
                    )
                )
        assert n == int(item["rows"])
    print(len(out), "triggers on", len(set(r["tic"] for r in out)), "targets")
    write("planetce.csv", out)


def local(r, q):
    p, t, w = [float(r[k]) for k in ("period", "epoch", "width")]
    try:
        b, e, h = [float(q[k]) for k in ("period", "epoch", "hours")]
    except (TypeError, ValueError):
        return
    if not (b > 0 and 0 < h < 24 * b and 1000 < e < 5000):
        return
    options = []
    for j in range(1, 5):
        i = round(p * j / b)
        if not 1 <= i <= 16 or math.gcd(i, j) != 1:
            continue
        near = abs(p * j / (b * i) - 1)
        if near > 0.002:
            continue
        diff = abs((t - e + p / 2) % p - p / 2)
        if diff <= min(0.15 * p, (w + h / 24) / 2):
            options.append((near, f"{i}/{j}", diff * 24))
    return min(options, default=None)


def match():
    cat = read("planetce.csv")
    print("TCEs", len(cat))
    for tag in ("pred", "control"):
        out = []
        for r in read("plane" + tag + ".csv"):
            targets = [x for x in cat if x["tic"] == r["tic"]]
            full = [a for x in targets if (a := close(r, x))]
            rough = [(a, x) for x in targets if (a := local(r, x))]
            hits = sorted(full, key=lambda a: a["relative_error"])
            result = dict(
                **r,
                listed=len(targets),
                aligned=len(full),
                nearby=len(rough),
                best="",
                file="",
                ratio="",
                period_tce="",
                epoch_tce="",
            )
            if hits:
                z = hits[0]
                result.update(
                    best=z["id"],
                    file=z["file"],
                    ratio=z["trial_over_tce"],
                    period_tce=z["tce_period"],
                    epoch_tce=z["tce_epoch"],
                )
            elif rough:
                a, x = min(rough, key=lambda z: z[0])
                result.update(
                    best=x["id"],
                    file=x["file"],
                    ratio=a[1],
                    period_tce=x["period"],
                    epoch_tce=x["epoch"],
                )
            out.append(result)
        for sign in ("1", "-1"):
            a = [x for x in out if x["sign"] == sign]
            print(
                tag,
                sign,
                len(a),
                "full",
                sum(x["aligned"] > 0 for x in a),
                "near only",
                sum(x["aligned"] == 0 and x["nearby"] > 0 for x in a),
            )
        write("plane" + tag + "tce.csv", out)


if __name__ == "__main__":
    if "--extract" in sys.argv:
        extract()
    else:
        match()
