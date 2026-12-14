"""Check historical Gaia photometry of the offset source against the TESS period."""

from astropy.table import Table
from astropy.time import Time
from pathlib import Path
from measure import write
import requests, csv, io, numpy as np

sid = "5271055170145701248"
url = "https://gea.esac.esa.int/"
pt, et = 1.04918, 1354.72
width = 1.43256


def fetch():
    f = Path("epoch175.bin")
    if not f.exists():
        params = dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
            ID=sid,
            RELEASE="Gaia DR3",
            DATA_STRUCTURE="DATAMODEL_STANDARD",
            FORMAT="votable",
            VALID_DATA="true",
        )
        r = requests.get(url + "data-server/data", params=params, timeout=100)
        r.raise_for_status()
        assert b"<VOTABLE" in r.content
        f.write_bytes(r.content)
    assert b'timeorigin="2455197.5" timescale="TCB"' in f.read_bytes()
    phot = Table.read(f, format="votable")
    query = (
        "SELECT source_id,frequency,frequency_error FROM gaiadr3.vari_eclipsing_binary WHERE source_id="
        + sid
    )
    r = requests.get(
        url + "tap-server/tap/sync",
        params=dict(request="doQuery", lang="ADQL", format="csv", query=query),
        timeout=90,
    )
    r.raise_for_status()
    entry = next(csv.DictReader(io.StringIO(r.text)))
    assert entry["source_id"] == sid
    freq = float(entry["frequency"])
    t = np.array(phot["g_transit_time"], float)
    time = Time(t + 2455197.5, format="jd", scale="tcb").tdb.jd - 2457000
    mag = np.array(phot["g_transit_mag"], float)
    ok = ~np.array(phot["variability_flag_g_reject"], bool) & np.isfinite(time + mag)
    t, time, mag = t[ok], time[ok], mag[ok]
    dt = 24 * ((time - et + pt / 2) % pt - pt / 2)
    sec = 24 * ((time - et) % pt - pt / 2)
    rank = np.argsort(np.argsort(-mag, kind="stable"), kind="stable") + 1
    relative = 1 - 10 ** (-0.4 * (mag - np.median(mag)))
    rows = [
        dict(
            gaia=sid,
            btjd=x,
            mag=y,
            primary_hours=a,
            secondary_hours=b,
            faint_rank=k,
            loss=z,
            gaia_frequency=freq,
            cat_phase=v * freq % 1,
        )
        for x, y, a, b, k, z, v in zip(time, mag, dt, sec, rank, relative, t)
    ]
    write("historical175.csv", rows)
    print(
        "Gaia period", 1 / freq, "n", len(rows), "in primary", sum(abs(dt) < width / 2)
    )
    for i in np.argsort(rank)[:3]:
        print(
            rank[i],
            round(mag[i], 4),
            round(dt[i], 3),
            round(sec[i], 3),
            round(relative[i], 3),
        )


if __name__ == "__main__":
    fetch()
