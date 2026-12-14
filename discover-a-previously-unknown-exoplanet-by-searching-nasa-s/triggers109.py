"""Extract public pipeline period and epoch comparisons for the new and previous samples."""

from pathlib import Path
import csv, requests, hashlib, re, time, sys
from measure import write
from io import StringIO

base = Path(__file__).parent
url = "https://archive.stsci.edu/missions/tess/catalogs/tce/"


def read(name):
    with (base / name).open() as f:
        return list(csv.DictReader(f))


def files():
    if "--update" in sys.argv:
        r = requests.get(
            "https://archive.stsci.edu/tess/bulk_downloads/bulk_downloads_tce.html",
            timeout=60,
        )
        r.raise_for_status()
        paths = re.findall('href="([^"]+tcestats.csv)"', r.text)
        names = [Path(v).name for v in paths]
        Path("sources109.txt").write_text("\n".join(names) + "\n")
    else:
        names = (base / "sources109.txt").read_text().splitlines()
    assert all(
        re.fullmatch(r"tess[0-9]+-s[0-9]{4}-s[0-9]{4}_dvr-tcestats\.csv", v)
        for v in names
    )
    assert len(set(names)) == len(names)
    return names


def get(name):
    f = Path(name)
    s1, s2 = map(int, re.search(r"-s(\d+)-s(\d+)_", name).groups())
    if f.exists():
        return f.read_bytes()
    if s1 == s2 and 98 <= s1 <= 109 and Path(f"tce{s1}.csv").exists():
        return Path(f"tce{s1}.csv").read_bytes()
    time.sleep(5)
    r = requests.get(url + name, timeout=150)
    r.raise_for_status()
    assert b"ticid" in r.content[:20000]
    f.write_bytes(r.content)
    return r.content


def run():
    tics = {r["tic"] for name in ["sample109.csv", "sector84.csv"] for r in read(name)}
    assert len(tics) == 144
    entries = []
    hits = []
    for f in files():
        try:
            data = get(f)
        except (requests.RequestException, AssertionError) as ex:
            print("retry", f, str(ex)[:90], flush=True)
            continue
        rows = StringIO(data.decode("utf-8-sig"))
        table = csv.DictReader(r for r in rows if not r.startswith("#"))
        n = 0
        for v in table:
            n += 1
            if v["ticid"] not in tics:
                continue
            hits.append(
                dict(
                    file=f,
                    tic=v["ticid"],
                    id=v["tceid"],
                    period=v["tce_period"],
                    epoch=v["tce_time0bt"],
                    hours=v["tce_duration"],
                    depth=v["tce_depth"],
                    snr=v["tce_model_snr"],
                )
            )
        entries.append(dict(file=f, sha=hashlib.sha256(data).hexdigest(), rows=n))
        print(len(entries), f, n, len(hits), flush=True)
    write("ledger109.csv", entries)
    write("triggers109.csv", hits)
    print(
        len(entries),
        sum(v["rows"] for v in entries),
        len(hits),
        len(set(r["tic"] for r in hits)),
        flush=True,
    )


if __name__ == "__main__":
    run()
