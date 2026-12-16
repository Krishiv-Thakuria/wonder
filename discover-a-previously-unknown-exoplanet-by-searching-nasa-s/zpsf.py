"""Fetch two small PSF products per red visit from public ZTF for the TOI-1438 test."""

import sys
from zpair import fits, read, write, base, np, requests, Path, time, hashlib
from shadow1438 import ground


def targets():
    t, c = ground()
    keep = {r["filefracday"] for r in t + c}
    return [
        r
        for r in read(base / "zpair.csv")
        if r["tag"] == "1438" and r["filefracday"] in keep
    ]


def filename(f, product):
    return Path("psf1438") / (f + "_" + product + ".fits")


def get(s, r, product):
    f = r["filefracday"]
    dest = filename(f, product)
    if not dest.exists():
        stem = f"ztf_{f}_{int(r['field']):06d}_{r['filtercode']}_c{int(r['ccdid']):02d}_o_q{r['qid']}_{product}.fits"
        url = f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{f[:4]}/{f[4:8]}/{f[8:]}/{stem}"
        time.sleep(2.5)
        q = s.get(url, timeout=65)
        q.raise_for_status()
        assert q.content.startswith(b"SIMPLE") and len(q.content) < 200000
        dest.write_bytes(q.content)
    a = fits.getdata(dest)
    return dict(
        file=f,
        product=product,
        width=a.shape[0],
        peak=a.max(),
        total=a.sum(),
        sha=hashlib.sha256(dest.read_bytes()).hexdigest(),
    )


def run():
    rows = targets()
    assert len(rows) == 40
    Path("psf1438").mkdir(exist_ok=True)
    out = []
    with requests.Session() as s:
        for r in rows:
            for product in ("sciimgdaopsfcent", "diffimgpsf"):
                try:
                    v = get(s, r, product)
                    print(len(out), v["file"], product, v["total"], flush=True)
                    out.append(v)
                except (requests.RequestException, OSError, AssertionError) as e:
                    print("retry", r["filefracday"], product, str(e)[:90], flush=True)
                    time.sleep(11)
    write("zpsf.csv", out)
    if "--science" in sys.argv:
        from ztf1438 import fetch

        Path("stamps").mkdir(exist_ok=True)
        for r in rows:
            fetch(r)


if __name__ == "__main__":
    run()
