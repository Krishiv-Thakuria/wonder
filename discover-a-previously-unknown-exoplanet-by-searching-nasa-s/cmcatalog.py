"""Cross-check CM Draconis and nearby TIC identifiers against TESS detections."""

from triggers109 import files, get, Path, hashlib, csv, requests, time, write, StringIO
from cmwindow import p, pb
import numpy as np

ids = {"199574208", "199574209", "199574210", "199574211", "1201149666"}
urls = {
    "toi": "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv",
    "ctoi": "https://exofop.ipac.caltech.edu/tess/download_ctoi.php?sort=ctoi&output=csv",
    "ps": "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+tic_id,pl_name,pl_orbper+from+pscomppars&format=csv",
}


def hit(f, tic, tag, value, epoch="", hours="", depth="", snr=""):
    try:
        period = float(value)
    except ValueError:
        period = float("nan")
    return dict(
        source=f,
        tic=tic,
        label=tag,
        period=period,
        ep=epoch,
        hours=hours,
        ppm=depth,
        snr=snr,
        p_over=period / p,
        binary_over=period / pb,
    )


def check():
    hits = []
    logs = []
    for f in files():
        buf = get(f)
        it = (x for x in StringIO(buf.decode("utf-8-sig")) if not x.startswith("#"))
        cols = next(it).strip().split(",")
        ti = cols.index("ticid")
        n = 0
        match = 0
        for row in it:
            n += 1
            if row.split(",", ti + 1)[ti] not in ids:
                continue
            r = dict(zip(cols, next(csv.reader([row]))))
            hits.append(
                hit(
                    f,
                    r["ticid"],
                    r["tceid"],
                    r["tce_period"],
                    r["tce_time0bt"],
                    r["tce_duration"],
                    r["tce_depth"],
                    r["tce_model_snr"],
                )
            )
            match += 1
        logs.append(
            dict(source=f, count=n, match=match, sha=hashlib.sha256(buf).hexdigest())
        )
    for tag, url in urls.items():
        f = Path("cmcurrent_" + tag + ".csv")
        if not f.exists() and Path(tag + ".csv").is_file():
            f = Path(tag + ".csv")
        if not f.exists():
            time.sleep(2)
            r = requests.get(url, timeout=100)
            r.raise_for_status()
            assert r.content[:100].lstrip(b'"').startswith((b"TIC ID", b"tic_id"))
            f.write_bytes(r.content)
        rows = list(csv.DictReader(f.open(encoding="utf-8-sig")))
        assert len(rows) > 500
        n = 0
        for r in rows:
            k = r.get("TIC ID", r.get("tic_id", "")).replace("TIC ", "")
            if k in ids:
                n += 1
                hits.append(
                    hit(
                        tag,
                        k,
                        r.get(tag.upper(), r.get("pl_name", "")),
                        r.get("Period (days)", r.get("pl_orbper", "")),
                    )
                )
        logs.append(
            dict(
                source=tag,
                count=len(rows),
                match=n,
                sha=hashlib.sha256(f.read_bytes()).hexdigest(),
            )
        )
    write("cmcatalog.csv", hits)
    write("cmchecked.csv", logs)
    print(len(logs), sum(k["count"] for k in logs), len(hits))
    for k in sorted(ids):
        a = [r for r in hits if r["tic"] == k]
        print(k, len(a), [r["source"] for r in a if r["source"] in urls])
        if a:
            print(
                "closest",
                [
                    (r["source"], r["period"])
                    for r in sorted(a, key=lambda r: abs(r["p_over"] - 1))[:3]
                ],
            )
            print(
                "distant from binary",
                [
                    (r["period"], r["ep"])
                    for r in a
                    if abs(r["binary_over"] * 2 - round(r["binary_over"] * 2)) > 0.05
                ][:10],
            )


if __name__ == "__main__":
    check()
