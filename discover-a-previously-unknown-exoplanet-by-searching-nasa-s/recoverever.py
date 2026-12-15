"""Read only the light-curve HDU of public EVEREST 2.0 K2 files and examine flags."""

from io import BytesIO
from astropy.io import fits
from backward import np, read, write, Path, base, k2fixed
from k2search import mask
import hashlib, sys, requests, time

folder = Path("ever")
outlier = 1 << 24


def fetch(epic, c):
    assert (
        epic.isdigit() and len(epic) == 9 and c in set(range(1, 9)) | set(range(12, 19))
    )
    f = folder / f"{epic}-{c}.fits"
    prefix = f"https://archive.stsci.edu/hlsps/everest/v2/c{c:02}/{epic[:4]}00000/{epic[4:]}/"
    url = prefix + f"hlsp_everest_k2_llc_{epic}-c{c:02}_kepler_v2.0_lc.fits"
    if f.exists():
        raw = f.read_bytes()
    else:
        time.sleep(5)
        with requests.get(
            url,
            headers={"Range": "bytes=0-575999", "Accept-Encoding": "identity"},
            stream=True,
            timeout=110,
        ) as res:
            res.raise_for_status()
            if res.status_code == 206:
                assert res.headers["Content-Range"].startswith("bytes 0-575999/")
            else:
                assert res.status_code == 200
            raw = res.raw.read(576000)
    with fits.open(BytesIO(raw)) as hd:
        assert (
            hd[0].header["KEPLERID"] == int(epic) and int(hd[0].header["CAMPAIGN"]) == c
        )
        assert hd[1].header["BJDREFI"] == 2454833
        info = hd[1].fileinfo()
        end = info["datLoc"] + info["datSpan"]
        assert end <= len(raw)
        a = hd[1].data
        t = a["TIME"].astype(float) - 2167
        y = np.array([a[k].astype(float) for k in ["FCOR", "FLUX"]]).T
        bits = a["QUALITY"].astype(int)
    if not f.exists():
        folder.mkdir(exist_ok=True)
        f.write_bytes(raw[:end])
    meta = dict(
        epic=epic,
        campaign=c,
        bytes=end,
        sha256=hashlib.sha256(raw[:end]).hexdigest(),
        clean=int((bits == 0).sum()),
        only_outlier=int((bits == outlier).sum()),
        url=url,
    )
    return (t, y, bits), meta


def extract(obs, row=None, include=False):
    t, y, bits = obs
    use = (bits == 0) | ((bits == outlier) & include)
    use &= np.isfinite(t) & np.isfinite(y).all(axis=1)
    if row is not None:
        use &= mask(t, row)
    if use.sum() < 700:
        return
    t, y = t[use], y[use]
    assert (np.diff(t) > 0).all()
    y = 1e6 * (y / np.median(y, axis=0) - 1)
    return t, y


def measure(obs, q):
    stats = {}
    for label, flag in [("clean", False), ("plus", True)]:
        data = extract(obs, include=flag)
        z = k2fixed(data, q) if data is not None else np.empty((0, 2))
        n = len(z)
        score = z.sum(axis=0) / np.sqrt(max(1, n))
        drop = (z.sum(axis=0) - z.max(axis=0)).min() / np.sqrt(n - 1) if n > 1 else 0.0
        stats.update(
            {
                label + "_" + k: v
                for k, v in dict(
                    n=n, cor=score[0], pld=score[1], lower=score.min(), drop=drop
                ).items()
            }
        )
    return stats


def pilot():
    ids = read(base / "backknown.csv")
    led = []
    test = []
    refs = {v["epic"]: v for v in read(base / "backprecise.csv")}
    for q in ids:
        k = q["epic"]
        try:
            obs, metadata = fetch(k, int(q["campaign"]))
        except (
            OSError,
            KeyError,
            ValueError,
            AssertionError,
            requests.RequestException,
        ) as ex:
            print("retry", k, type(ex).__name__, str(ex)[:100], flush=True)
            continue
        led.append(metadata)
        test.append(dict(star=q["star"], epic=k, version="initial", **measure(obs, q)))
        if k in refs:
            r = refs[k]
            for label, period, epoch in [
                ("fit", "p1", "e1"),
                ("catalog", "reference", "t0"),
            ]:
                trial = dict(q, period=r[period], epoch=r[epoch])
                test.append(
                    dict(star=q["star"], epic=k, version=label, **measure(obs, trial))
                )
        print(
            q["star"],
            len(test),
            metadata["clean"],
            metadata["only_outlier"],
            flush=True,
        )
        write("everfiles.csv", led)
        write("evercontrols.csv", test)
    print(len(led), "files", len(test), "trials")


def report(rows):
    for q in rows:
        if q["version"] == "fit":
            print(
                q["star"],
                q["clean_n"],
                q["plus_n"],
                round(float(q["clean_lower"]), 2),
                round(float(q["plus_lower"]), 2),
            )
    for label in ("initial", "fit", "catalog"):
        data = [v for v in rows if v["version"] == label]
        for use in ("clean", "plus"):
            passes = [
                v
                for v in data
                if int(v[use + "_n"]) >= 3
                and float(v[use + "_lower"]) >= 3
                and float(v[use + "_drop"]) >= 2
            ]
            print(label, use, len(passes), "of", len(data))


if __name__ == "__main__":
    if "--offline" in sys.argv:
        report(read(base / "evercontrols.csv"))
    else:
        pilot()
        report(read("evercontrols.csv"))
