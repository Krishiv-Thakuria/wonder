"""Blind 0.7 to 30 day scan on independently filtered raw TOI-1741 aperture photometry."""

from direct1438 import fits, np, Path, detrend, search
from test1741 import stars, files, product


def extract(f):
    product(f)
    a = fits.getdata(f, 1)
    z = np.column_stack(
        [a[k] for k in ("TIME", "SAP_FLUX", "SAP_BKG", "POS_CORR1", "POS_CORR2")]
    )
    m = (a["QUALITY"] == 0) & np.isfinite(z).all(1)
    for p, e, h in [(10.940838923313398, 1692.377507, 0.12), (198.312, 1865.2, 0.36)]:
        m &= abs((z[:, 0] - e + p / 2) % p - p / 2) > h
    return detrend(z[m])


if __name__ == "__main__":
    line = next(r for r in stars if r.startswith("198206613\t"))
    blocks = []
    for f in sorted(sum(files(line), [])):
        a = extract(f)
        s = int(f.split("-")[1][1:])
        blocks.append(np.column_stack([a, np.full(len(a), s)]))
    z = np.vstack(blocks)
    np.save("raw1741.npy", z)
    search(z[:, :3], "all", "direct1741")
