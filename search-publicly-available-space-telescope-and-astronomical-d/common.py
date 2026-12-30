"""Small, restartable, sequential HTTPS cache. No code from the archives is run."""
from pathlib import Path
import time
import requests

C = Path("cache")
O = Path("out")
for path in [C, O]:
    path.mkdir(exist_ok=True)
session = requests.Session()
session.headers["User-Agent"] = "wonder-wd-photometry/1.0 (public astronomy research)"


def fetch(path, url, *, params=None, fits=False, interval=0.4):
    if path.is_file():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".tmp")
    for attempt in range(4):
        try:
            time.sleep(interval)
            with session.get(url, params=params, timeout=(12, 90), stream=True) as r:
                r.raise_for_status()
                with temp.open("wb") as file:
                    for buf in r.iter_content(131072):
                        file.write(buf)
            if fits:
                with temp.open("rb") as file:
                    if file.read(6) != b"SIMPLE" or temp.stat().st_size % 2880:
                        raise OSError("invalid FITS file")
            temp.replace(path)
            return path
        except (requests.RequestException, OSError) as exc:
            if attempt == 3 or getattr(getattr(exc, 'response', None),'status_code',0) == 404:
                raise
            time.sleep(5 * 2**attempt)
