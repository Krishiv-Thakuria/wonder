"""Resumable download of the original TESS postage stamps when transfer is interrupted."""

from extras_source import config, points, fits, Path
import time, requests, sys, hashlib


def copy(f):
    s, k = f.split("-")[1:3]
    path = s + "/" + "/".join(k[i : i + 4] for i in range(0, 16, 4)) + "/" + f
    tmp = Path(f + ".partial")
    url = "https://stpubdata.s3.amazonaws.com/tess/public/tid/" + path
    time.sleep(2)
    r = requests.head(url, timeout=40)
    r.raise_for_status()
    expected = r.headers["ETag"].strip('"')
    length = int(r.headers["Content-Length"])
    assert len(expected) == 32 and length < 200000000

    def verified(source):
        with source.open("rb") as h:
            actual = hashlib.file_digest(h, "md5").hexdigest()
        if actual != expected:
            raise OSError("Hash mismatch for " + f)
        with fits.open(source) as hd:
            assert hd[0].header["TICID"] == int(k) and len(hd[1].data) > 1000
        print(f, actual, flush=True)

    if Path(f).exists():
        verified(Path(f))
        return
    if tmp.exists() and tmp.stat().st_size == length:
        verified(tmp)
        tmp.replace(f)
        return
    if not tmp.exists():
        try:
            r = requests.get(url, timeout=80)
            r.raise_for_status()
            if len(r.content) == length:
                tmp.write_bytes(r.content)
                verified(tmp)
                tmp.replace(f)
                return
        except requests.RequestException as ex:
            print(f, str(ex)[:100], flush=True)
    for chunk in range(120):
        lower = tmp.stat().st_size if tmp.exists() else 0
        success = False
        for base in [
            "https://archive.stsci.edu/missions/tess/tid/",
            "https://stpubdata.s3.amazonaws.com/tess/public/tid/",
        ]:
            time.sleep(1.25)
            try:
                r = requests.get(
                    base + path,
                    headers={"Range": f"bytes={lower}-{lower + 4194303}"},
                    timeout=75,
                )
                r.raise_for_status()
                if r.status_code != 206:
                    continue
                cr = r.headers["content-range"].split()[-1]
                extent, size = cr.split("/")
                start, end = map(int, extent.split("-"))
                assert (
                    start == lower
                    and len(r.content) == end - start + 1
                    and int(size) < 200000000
                )
                with tmp.open("ab") as h:
                    h.write(r.content)
                success = True
                if end + 1 == int(size):
                    verified(tmp)
                    tmp.replace(f)
                    return
                break
            except requests.RequestException as ex:
                print(f, str(ex)[:100], flush=True)
        if not success:
            raise OSError(f)


if __name__ == "__main__":
    for k in sys.argv[1:] or config:
        for name in points(k)[0]:
            try:
                copy(name.replace("_lc.fits", "_tp.fits"))
            except OSError:
                print("retry later", name, flush=True)
