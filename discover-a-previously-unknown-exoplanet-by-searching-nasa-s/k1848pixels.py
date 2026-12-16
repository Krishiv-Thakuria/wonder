"""Stream Kepler target pixels and preserve aperture, inner and outer flux series."""

from k1848 import source, tic, write, np, Path
from beatfetch import get, fits, requests, BytesIO
from hashlib import sha256
import gzip

root = "https://stpubdata.s3.amazonaws.com/kepler/public/target_pixel_files/0091/009177629/"
cache = Path("pixels1848")


def unpack(b, q):
    with fits.open(BytesIO(gzip.decompress(b)), memmap=False) as f:
        h = f[0].header
        assert str(h["KEPLERID"]) == tic and int(h["QUARTER"]) == q
        x = f[2].header
        mask = f[2].data
        inside = (mask & 1) > 0
        ap = (mask[inside] & 2) > 0
        j, i = np.where(inside)
        xy = np.array([i + 1 - x["CRPIX1"], j + 1 - x["CRPIX2"]])
        pc = np.array([[x["PC1_1"], x["PC1_2"]], [x["PC2_1"], x["PC2_2"]]])
        loc = (pc @ xy) * 3600 * np.array([x["CDELT1"], x["CDELT2"]])[:, None]
        a = f[1].data
        t = a["TIME"].astype(float)
        v = a["FLUX"][:, inside].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(v).all(1)
        t, v = t[ok], v[ok]
        assert len(t) > 100 and (np.diff(t) > 0).all()
        return dict(channel=h["CHANNEL"], xy=xy, loc=loc, ap=ap, t=t, v=v.astype("f4"))


def load(r):
    with np.load(cache / (r["name"] + ".npz")) as d:
        assert str(d["sha"]) == r["sha"]
        return {k: d[k].copy() for k in d.files}


def run():
    rows = []
    cache.mkdir(exist_ok=True)
    plan = [
        v
        for phase in ("train", "check", "confirm")
        for v in source(f"inside02_{phase}.csv")
        if v["kic"] == tic
    ]
    assert len(plan) == 17
    with requests.Session() as session:
        for r in sorted(plan, key=lambda x: int(x["q"])):
            q = int(r["q"])
            name = r["name"].replace("_llc.fits", "_lpd-targ.fits.gz")
            dst = cache / (name + ".npz")
            if not dst.exists():
                b = get(session, root + name)
                m = unpack(b, q)
                tmp = dst.with_suffix(".tmp.npz")
                np.savez_compressed(tmp, sha=sha256(b).hexdigest(), **m)
                tmp.replace(dst)
            with np.load(dst) as d:
                rows.append(
                    dict(
                        q=q,
                        sample=r["sample"],
                        name=name,
                        sha=str(d["sha"]),
                        channel=int(d["channel"]),
                        n=len(d["t"]),
                        mask=d["ap"].sum(),
                        total=len(d["ap"]),
                    )
                )
            print(
                q,
                rows[-1]["channel"],
                rows[-1]["n"],
                rows[-1]["mask"],
                rows[-1]["total"],
                flush=True,
            )
            write("k1848files.csv", rows)


if __name__ == "__main__":
    run()
