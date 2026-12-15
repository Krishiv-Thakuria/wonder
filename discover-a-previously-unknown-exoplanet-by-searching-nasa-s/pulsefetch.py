"""Download the public NANOGrav 15 year timing release with a resumable stream."""

import hashlib
import time
from pathlib import Path

import requests

url = "https://zenodo.org/records/16051178/files/NANOGrav15yr_PulsarTiming_v2.1.0.tar.gz?download=1"
path = Path("waves.tar.gz")
size = 638719668
md5 = "557d42dd8486a5f8272d90dec9b228a8"


def verify():
    with path.open("rb") as f:
        h = hashlib.file_digest(f, "md5").hexdigest()
    if h != md5:
        raise ValueError(f"Release mismatch: {h}")
    print(h, flush=True)


def download():
    for i in range(10):
        n = path.stat().st_size if path.exists() else 0
        if n == size:
            break
        if n > size:
            raise ValueError("Local archive too long")
        if i:
            time.sleep(min(100, 10 * i))
        try:
            headers = {"Accept-Encoding": "identity"}
            if n:
                headers.update(Range=f"bytes={n}-")
            with requests.get(url, stream=True, timeout=180, headers=headers) as r:
                print(n, r.status_code, r.headers.get("Content-Range"), flush=True)
                r.raise_for_status()
                if n and (
                    r.status_code != 206
                    or r.headers["Content-Range"] != f"bytes {n}-{size - 1}/{size}"
                ):
                    raise ValueError("Bad continuation")
                with path.open("ab") as out:
                    for chunk in r.iter_content(1024 * 1024):
                        if out.tell() + len(chunk) > size:
                            raise ValueError("Response too long")
                        out.write(chunk)
                        if out.tell() % (32 * 1024**2) == 0:
                            print(out.tell(), flush=True)
        except requests.RequestException as e:
            print(type(e).__name__, flush=True)
    verify()


if __name__ == "__main__":
    download()
