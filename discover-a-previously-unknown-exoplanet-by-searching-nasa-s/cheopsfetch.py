"""Retrieve only the public visit photometry for stars with testable predictions."""

from cheopssample import (
    base,
    url,
    columns_as_lists,
    read,
    write,
    Path,
    json,
    requests,
    hashlib,
)
from urllib.parse import quote
import time, sys, re
import numpy as np

store = Path("chphot")
names = "file_key obj_date_bjd_vect photom_flux_raw_vect photom_flux_raw_vect_err photom_flux_vect photom_event_vect photom_roll_angle_vect photom_background_vect photom_centroid_x_vect photom_centroid_y_vect".split()
digest = "7b69eb1bec7db8796e2b944f19152dc1e2c6faacdf4835da097587b0c000e904"


def targets():
    assert hashlib.sha256((base / "cheopsplan.csv").read_bytes()).hexdigest() == digest
    return {r["tic"] for r in read(base / "cheopsplan.csv") if int(r["centers"]) >= 3}


def latest():
    """Use the last available reduction per pointing, selected only by version."""
    stars = targets()
    rows = [v for v in read(base / "cheopsvisits.csv") if v["tic"] in stars]
    assert len(rows) == 130
    by = {}
    for v in sorted(rows, key=lambda v: v["file_key"]):
        root = v["file_key"].rsplit("_V", 1)[0]
        if root in by:
            assert (v["tic"], v["bjd_start"]) == (
                by[root]["tic"],
                by[root]["bjd_start"],
            )
        by[root] = v
    assert len(by) == 93
    return list(by.values())


def ingest(v, reply):
    fields = columns_as_lists(reply, names)
    assert set(fields["file_key"]) == {v["file_key"]}
    data = np.column_stack([np.array(fields[k], dtype=float) for k in names[1:]])
    # DACE uses RJD with a 2400000 day offset. Store times relative to BJD 2457000.
    data[:, 0] -= 57000
    t = data[:, 0]
    assert np.isfinite(t).all() and len(t) > 0
    assert t.min() >= float(v["bjd_start"]) - 2457000 - 0.005
    assert t.max() <= float(v["bjd_end"]) - 2457000 + 0.005
    assert np.all(np.diff(np.sort(t)) > 0)
    return data[np.argsort(t)]


def file(v):
    assert re.fullmatch("CH_PR[0-9]+_TG[0-9]+_V[0-9]+", v["file_key"])
    return store / (v["file_key"] + ".npz")


def visit(v):
    f = file(v)
    if not f.exists():
        assert v["status_published"] == v["db_lc_available"] == "True"
        time.sleep(3)
        q = dict(
            aperture="default",
            filters=json.dumps({"file_key": {"equal": [v["file_key"]]}}),
            sort="{}",
        )
        endpoint = url + "photometry/" + quote(v["obj_id_catname"], safe="")
        r = requests.post(
            endpoint, json=q, headers={"Accept": "application/json"}, timeout=110
        )
        r.raise_for_status()
        a = ingest(v, r.json())
        np.savez_compressed(
            f.with_suffix(".tmp.npz"), a=a, sha=hashlib.sha256(r.content).hexdigest()
        )
        f.with_suffix(".tmp.npz").replace(f)
    with np.load(f) as h:
        return h["a"], str(h["sha"])


def fetch():
    store.mkdir(exist_ok=True)
    stars = targets()
    visits = [v for v in read(base / "cheopsvisits.csv") if v["tic"] in stars]
    assert len(visits) == 130
    rows = []
    for v in visits:
        try:
            a, sha = visit(v)
        except (
            OSError,
            ValueError,
            KeyError,
            AssertionError,
            requests.RequestException,
        ) as exc:
            print(
                "retry", v["file_key"], type(exc).__name__, str(exc)[:100], flush=True
            )
            continue
        rows.append(
            dict(
                tic=v["tic"],
                file_key=v["file_key"],
                sha=sha,
                n=len(a),
                clean=int(sum(a[:, 4] == 0)),
                start=a[0, 0],
                end=a[-1, 0],
            )
        )
        print("visit", len(rows), v["file_key"], len(a), flush=True)
    if rows:
        write("cheopsfiles.csv", rows)
    assert len(rows) == len(visits) or "--allow-missing" in sys.argv


if __name__ == "__main__":
    fetch()
