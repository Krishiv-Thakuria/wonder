"""Localize the light excess following apparent dips in TIC 140045537."""

from astropy.io import fits
from astropy.wcs import WCS
import json, hashlib, requests
from emberbridge import base, Path, read, np, write
from neighbors1438 import tic

name = "tess2026164183000-s0105-0000000140045537-0307-s_tp.fits"


def get():
    if not Path(name).exists():
        r = requests.get(
            "https://stpubdata.s3.amazonaws.com/tess/public/tid/s0105/0000/0001/4004/5537/"
            + name,
            timeout=180,
        )
        r.raise_for_status()
        assert r.content.startswith(b"SIMPLE")
        Path(name).write_bytes(r.content)
    print("SHA", hashlib.sha256(Path(name).read_bytes()).hexdigest())
    s = Path("glint_stars.json")
    if not s.exists() and not (base / s).exists():
        tic(140045537, 329.409819753162, -51.0087561610231, 0.012, "2153")
        a = json.loads(Path("cone2153.json").read_text())["data"]
        s.write_text(
            json.dumps(
                [
                    {
                        k: r.get(k)
                        for k in [
                            "ID",
                            "ra",
                            "dec",
                            "Tmag",
                            "pmRA",
                            "pmDEC",
                            "plx",
                            "Teff",
                            "GAIA",
                        ]
                    }
                    for r in a
                    if r.get("Tmag") and r["Tmag"] < 15
                ],
                indent=2,
            )
        )
    a = json.loads((s if s.exists() else base / s).read_text())
    with fits.open(name) as h:
        d = h[1].data
        ok = (
            (d["QUALITY"] == 0)
            & np.isfinite(d["TIME"])
            & np.isfinite(d["POS_CORR1"])
            & np.isfinite(d["POS_CORR2"])
        )
        t, y, dx, dy = [
            d[k][ok].astype(float) for k in ["TIME", "FLUX", "POS_CORR1", "POS_CORR2"]
        ]
        w = WCS(h[2].header)
        mask = h[2].data

    def coords(r):
        ra = r["ra"] + r["pmRA"] * 26.5 / 3.6e6 / np.cos(np.radians(r["dec"]))
        dec = r["dec"] + r["pmDEC"] * 26.5 / 3.6e6
        return np.array(w.world_to_pixel_values(ra, dec))

    return t, y, dx, dy, mask, {str(r["ID"]): coords(r) for r in a}


def run():
    t, y, dx, dy, mask, stars = get()
    m = (mask & 2) > 0
    assert y.shape[1:] == (11, 11) and np.isfinite(y).all()
    wd = stars["140045537"]
    md = stars["140045538"]
    paths = [Path("glint2153_events.csv"), base / "glint2153_events.csv"]
    rows = read(next(f for f in paths if f.exists()))
    i, j = np.indices((11, 11))
    region = (abs(j - 4.5) <= 2.5) & (abs(i - 6.5) <= 2.5)
    stats = []
    images = []
    trace = []
    for n, r in enumerate(
        [v for v in rows if v["sign"] == "1" and v["name"] == "WD2153"]
    ):
        when = float(r["time"])
        d = (t - when) * 1440
        core = abs(d) < float(r["window"]) / 120
        flash = (d > 6) & (d < 21)
        pre = (d > -24) & (d < -7)
        assert min(sum(core), sum(pre), sum(flash)) >= 3
        ref = y[pre].mean(0)
        excess = y[flash].mean(0) - ref

        # Estimate centroid relative to the light in the same square
        # before the excess, avoiding any weak or negative net changes.
        def where(a):
            q = a * region
            return np.array([(k * q).sum() / q.sum() for k in [j, i]])

        motion = np.array([u[flash].mean() - u[pre].mean() for u in [dx, dy]])
        position = (
            where(excess) - where(ref) - motion + md
            if excess.sum() > 500
            else np.full(2, np.nan)
        )
        out = dict(
            event=n + 1,
            when=when,
            covered=sum(core),
            pixels=sum(m.ravel()),
            x_md=md[0],
            y_md=md[1],
            x_wd=wd[0],
            y_wd=wd[1],
            x=position[0],
            y=position[1],
            dist_md=np.linalg.norm(position - md),
            dist_wd=np.linalg.norm(position - wd),
            motion=np.linalg.norm(motion),
        )
        for key, sel in [("stamp", np.ones_like(m)), ("aperture", m)]:
            a = y[:, sel].sum(1)
            out[key + "_before"] = a[pre].mean()
            out[key + "_during"] = a[core].mean() - a[pre].mean()
            out[key + "_after"] = a[flash].mean() - a[pre].mean()
        stats.append(out)
        for k in np.flatnonzero(abs(d) < 45):
            trace.append(
                dict(
                    event=n + 1,
                    d=d[k],
                    t=t[k],
                    full=(y[k] - ref).sum(),
                    aperture=(y[k] - ref)[m].sum(),
                )
            )
        for v, u in np.ndindex((11, 11)):
            images.append(
                dict(
                    event=n + 1,
                    x=u,
                    y=v,
                    aperture=int(m[v, u]),
                    before=ref[v, u],
                    excess=excess[v, u],
                )
            )
        print(
            n + 1,
            np.round(
                [
                    out[k]
                    for k in [
                        "dist_md",
                        "dist_wd",
                        "motion",
                        "stamp_during",
                        "stamp_after",
                        "aperture_during",
                        "aperture_after",
                    ]
                ],
                4,
            ),
        )
    write("glint_positions.csv", stats)
    write("glint_stamp.csv", images)
    write("glint_series.csv", trace)


if __name__ == "__main__":
    run()
