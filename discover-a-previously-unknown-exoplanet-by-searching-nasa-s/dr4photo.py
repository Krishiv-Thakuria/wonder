"""Read Gaia DR4 light curves of the two candidates, their neighbors and one known eclipsing source."""

from hashlib import sha256
from pathlib import Path
from astropy.table import Table
from astropy.time import Time
import numpy as np
import requests, time
from beatlist import write

sources = {
    "6257f": 2289861985663068160,
    "6257b": 2289861989958240384,
    "1438f": 2268101727130482304,
    "1438b": 2268101727131230464,
    "control": 5271055170145701248,
}


def retrieve(k, source, kind="EPOCH_PHOTOMETRY"):
    f = Path(k + kind + ".xml")
    if not f.exists():
        time.sleep(7)
        r = requests.get(
            "https://gea.esac.esa.int/data-server/data",
            params=dict(
                RETRIEVAL_TYPE=kind,
                ID=source,
                RELEASE="Gaia DR4",
                DATA_STRUCTURE="DATAMODEL_STANDARD",
                FORMAT="votable",
            ),
            timeout=150,
        )
        r.raise_for_status()
        if b"<VOTABLE" not in r.content:
            raise ValueError(str(r.content[:120]))
        f.write_bytes(r.content)
    b = f.read_bytes()
    assert b'timeorigin="2455197.5" timescale="TCB"' in b
    assert any(
        b'name="source_id"' in t and f'value="{source}"'.encode() in t
        for t in b.splitlines()
    )
    return Table.read(f, format="votable"), sha256(b).hexdigest()


def clean(a):
    return np.array(np.ma.asarray(a, dtype=float).filled(np.nan))


def extract():
    rec, meta = [], []
    for k, sid in sources.items():
        try:
            a, h = retrieve(k, sid)
        except Exception as ex:
            print(k, type(ex).__name__, str(ex)[:95])
            continue
        print(k, len(a), flush=True)
        meta.append(dict(star=k, source_id=sid, sha256=h, n=len(a)))
        info = {}
        for band in ["g", "bp", "rp"]:
            for field in ["obs_time", "flux", "flux_error"]:
                col = band + "_" + field
                y = clean(a[col])
                if field == "obs_time":
                    keep = np.isfinite(y)
                    y[keep] = (
                        Time(2455197.5, y[keep], format="jd", scale="tcb").tdb.jd
                        - 2457000
                    )
                info[col] = y
        for i in range(len(a)):
            rec.append(
                dict(
                    star=k,
                    transit_id=int(a["transit_id"][i]),
                    n=int(a["g_n_obs"][i] or 0),
                    **{c: x[i] for c, x in info.items()},
                    **{c: str(a[c][i]) for c in a.colnames if c.endswith("flags")},
                )
            )
    write("dr4files.csv", meta)
    write("dr4flux.csv", rec)


if __name__ == "__main__":
    extract()
