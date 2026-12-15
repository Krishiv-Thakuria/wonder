"""Kepler long cadence. Preserve six quarters until after publishing the forecasts."""

from beatlist import read, write, Path
from astropy.io import fits
from io import BytesIO
import hashlib, re, sys, time, requests
import numpy as np

stamps = """2009131105131 2009166043257 2009259160929 2009350155506 2010078095331 2010174085026 2010265121752 2010355172524 2011073133259 2011177032512 2011271113734 2012004120508 2012088054726 2012179063303 2012277125453 2013011073258 2013098041711 2013131215648""".split()
# Some targets have a shorter Q4 product. It is reserved in either case.
quarter = {s: i for i, s in enumerate(stamps)}
quarter["2010009091648"] = 4
folder = Path("quarters")


def path(kic, q):
    return folder / f"{kic}_{q}.npz"


def leg(q):
    return "test" if q % 3 == 1 else "train"


def cloud_location(kic):
    from urllib.parse import urlencode

    key = str(kic).zfill(9)
    root = "https://stpubdata.s3.amazonaws.com/"
    prefix = f"kepler/public/lightcurves/{key[:4]}/{key}/"
    return root + prefix, root + "?" + urlencode({"list-type": "2", "prefix": prefix})


def archive(kic):
    k = str(kic).zfill(9)
    return f"https://archive.stsci.edu/missions/kepler/lightcurves/{k[:4]}/{k}/"


def unpack(blob, kic, q):
    with fits.open(BytesIO(blob), memmap=False) as f:
        h = f[0].header
        assert h["KEPLERID"] == int(kic) and h["QUARTER"] == q
        a = f[1].data
        t = a["TIME"].astype(float)
        # Safe-mode, coarse pointing, cosmic ray and other quality flags excluded.
        good = (a["SAP_QUALITY"] == 0) & np.isfinite(t)
        y = np.array([a[k] for k in ["PDCSAP_FLUX", "SAP_FLUX"]], float)
        good &= np.isfinite(y).all(0) & (y > 0).all(0)
        t, y = t[good], y[:, good]
        assert np.all(np.diff(t) > 0)
        return t, y.astype("f4")


def get(sess, url):
    for i in range(3):
        time.sleep(1.6 + 6 * i)
        try:
            r = sess.get(url, timeout=75)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if i == 2:
                raise


def run(
    mode, controls=False, only=None, *, fields="beatstars.csv", prefix="beatfiles_"
):
    assert mode in ("train", "test")
    folder.mkdir(exist_ok=True)
    rows = []
    failures = []
    with requests.Session() as sess:
        for host in read(fields):
            if controls and not host["hidden"]:
                continue
            kic = host["kic"]
            if only is not None and kic != only:
                continue
            if "--cloud" in sys.argv:
                base, index = cloud_location(kic)
            else:
                base = index = archive(kic)
            listing = folder / f"{kic}.txt"
            if not listing.exists():
                html = get(sess, index).decode()
                if "--cloud" in sys.argv:
                    assert "<IsTruncated>false</IsTruncated>" in html
                found = sorted(
                    set(
                        re.findall(r"kplr" + kic.zfill(9) + r"-(\d{13})_llc.fits", html)
                    )
                )
                assert found and set(found) <= set(quarter), (kic, found)
                assert len({quarter[s] for s in found}) == len(found)
                listing.write_text("\n".join(found) + "\n")
            for stamp in listing.read_text().split():
                q = quarter[stamp]
                if leg(q) != mode:
                    continue
                file = path(kic, q)
                name = f"kplr{kic.zfill(9)}-{stamp}_llc.fits"
                try:
                    if not file.exists():
                        blob = get(sess, base + name)
                        t, y = unpack(blob, kic, q)
                        temp = file.with_suffix(".tmp.npz")
                        np.savez_compressed(
                            temp, t=t, y=y, sha=hashlib.sha256(blob).hexdigest()
                        )
                        temp.replace(file)
                    with np.load(file) as f:
                        rows.append(
                            dict(
                                kic=kic,
                                q=q,
                                name=name,
                                n=len(f["t"]),
                                sha=str(f["sha"]),
                            )
                        )
                    print(len(rows), kic, q, rows[-1]["n"], flush=True)
                except Exception as exc:
                    print("retry", kic, q, exc, flush=True)
                    failures.append((kic, q))
    if failures:
        raise RuntimeError(failures)
    write(
        (f"beat{only}_" if only else ("beatctrl_" if controls else prefix))
        + mode
        + ".csv",
        rows,
    )


if __name__ == "__main__":
    run(sys.argv[1], "--controls" in sys.argv)
