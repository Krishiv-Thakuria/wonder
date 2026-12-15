"""Retrieve 222 latest-version CHEOPS files or 77 TESS sectors for the co-orbital search."""

from cheopsfetch import (
    visit,
    read,
    write,
    store,
    base,
    Path,
    hashlib,
    np,
    requests,
    sys,
    re,
    time,
)
from astropy.io import fits
from io import BytesIO

folder = Path("trojans")
digest = "38486b9b0f263e35580fb0d0a384526703c681bddf214ae992b71cf1b8961157"


def load_tess(v):
    name = v["name"]
    assert re.fullmatch(r"tess\d+-s\d{4}-\d{16}-\d+-s_lc\.fits", name)
    s, k = name.split("-")[1:3]
    assert int(k) == int(v["tic"])
    f = folder / (name + ".npz")
    if not f.exists():
        path = "/".join([s, *[k[i : i + 4] for i in range(0, 16, 4)], name])
        time.sleep(4)
        r = requests.get(
            "https://stpubdata.s3.amazonaws.com/tess/public/tid/" + path, timeout=160
        )
        r.raise_for_status()
        with fits.open(BytesIO(r.content), memmap=False) as h:
            assert h[0].header["TICID"] == int(k) and h[0].header["SECTOR"] == int(
                s[1:]
            )
            y = h[1].data
            a = np.column_stack(
                [
                    y[field]
                    for field in (
                        "TIME",
                        "PDCSAP_FLUX",
                        "SAP_FLUX",
                        "QUALITY",
                        "PDCSAP_FLUX_ERR",
                        "SAP_FLUX_ERR",
                    )
                ]
            ).astype(float)
            good = (
                (a[:, 3] == 0)
                & np.isfinite(a).all(axis=1)
                & (a[:, [1, 2, 4, 5]] > 0).all(axis=1)
            )
            a = a[good]
            assert np.all(np.diff(a[:, 0]) > 0)
        tmp = f.with_suffix(".tmp.npz")
        np.savez_compressed(tmp, a=a, sha=hashlib.sha256(r.content).hexdigest())
        tmp.replace(f)
    with np.load(f) as z:
        return z["a"], str(z["sha"])


def run(which):
    assert hashlib.sha256((base / "trojanplan.csv").read_bytes()).hexdigest() == digest
    assert which in ("cheops", "tess")
    ch = which == "cheops"
    (store if ch else folder).mkdir(exist_ok=True)
    jobs = read(base / ("trojanvisits.csv" if ch else "trojantess.csv"))
    assert len(jobs) == (222 if ch else 77)
    out = []
    for v in jobs:
        name = v["file_key" if ch else "name"]
        try:
            a, sha = (visit if ch else load_tess)(v)
        except (
            AssertionError,
            KeyError,
            OSError,
            ValueError,
            requests.RequestException,
        ) as exc:
            print("retry", name, type(exc).__name__, str(exc)[:80], flush=True)
            continue
        out.append(
            dict(
                tic=v["tic"],
                name=name,
                sha=sha,
                n=len(a),
                clean=int(sum(a[:, 4] == 0)) if ch else len(a),
            )
        )
        print(which, len(out), name, len(a), flush=True)
    if out:
        write("trojanfiles_" + which + ".csv", out)
    assert len(out) == len(jobs) or "--allow-missing" in sys.argv


if __name__ == "__main__":
    run(sys.argv[1])
