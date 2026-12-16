"""Look for simultaneous dimming in other TESS apertures on the same CCD."""

from compact109 import (
    Path,
    sys,
    read,
    write,
    np,
    fits,
    hashlib,
    requests,
    time,
    load,
    base,
    collect,
    cache,
)
from cmwindow import source, ep, pb
from cmlong import profile
from scipy.stats import median_abs_deviation as mad
from io import BytesIO
import re
from collections import defaultdict


def visits():
    m = {
        int(r["sector"]): int(r["cycle"])
        for r in source("cmwindow.csv")
        if int(r["sector"]) >= 16 and float(r["minutes"]) < 95
    }
    m[56] = 19
    assert len(m) == 14
    return m


def index():
    selected = {}
    for v in source("cmdra_files.csv"):
        s = int(v["sector"])
        if s not in visits():
            continue
        ref = Path(v["name"].replace("s_lc", "s_tp"))
        h = fits.getheader(ref)
        for f in sorted(Path("..").glob(f"*/tess*-s{s:04d}-*-s_lc.fits")):
            if f.is_symlink() or not f.is_file() or f.name in selected:
                continue
            u = fits.getheader(f)
            if (
                u["TICID"] == 199574208
                or u["CCD"] != h["CCD"]
                or u["CAMERA"] != h["CAMERA"]
            ):
                continue
            x = (u["RA_OBJ"] - h["RA_OBJ"]) * np.cos(np.radians(h["DEC_OBJ"]))
            y = u["DEC_OBJ"] - h["DEC_OBJ"]
            d = np.hypot(x, y)
            if d < 0.08:
                continue
            selected[f.name] = dict(
                sector=s,
                cam=h["CAMERA"],
                ccd=h["CCD"],
                tic=u["TICID"],
                mag=u["TESSMAG"],
                deg=d,
                name=f.name,
                sha=hashlib.sha256(f.read_bytes()).hexdigest(),
            )
    print(len(selected), len(set(r["tic"] for r in selected.values())))
    write("cmcontrolfiles.csv", list(selected.values()))


def file(r):
    name = r["name"]
    assert re.fullmatch("tess[0-9]+-s[0-9]{4}-[0-9]{16}-[0-9]+-s_lc[.]fits", name)
    f = Path(name)
    if "--local" in sys.argv:
        f = next(p for p in Path("..").glob("*/" + name) if not p.is_symlink())
    if f.exists():
        b = f.read_bytes()
    else:
        sec, k = name.split("-")[1:3]
        dirs = "/".join(k[j : j + 4] for j in range(0, 16, 4))
        time.sleep(4)
        a = requests.get(
            f"https://stpubdata.s3.amazonaws.com/tess/public/tid/{sec}/{dirs}/{name}",
            timeout=100,
        )
        a.raise_for_status()
        b = a.content
    if "sha" in r:
        assert hashlib.sha256(b).hexdigest() == r["sha"]
    if not f.exists() and b.startswith(b"SIMPLE"):
        with f.open("xb") as stream:
            stream.write(b)
    return fits.open(BytesIO(b), memmap=False)


def samples(sector, refs):
    v = next(r for r in source("cmdra_files.csv") if int(r["sector"]) == sector)
    if "--local" in sys.argv:
        t, y = load(v["name"])
        with fits.open(v["name"].replace("s_lc", "s_tp")) as h:
            a = h[1].data
            good = np.isfinite(a["TIME"])
            u = a["TIME"][good].astype(float)
            i = np.clip(np.searchsorted(u, t), 1, len(u) - 1)
            i -= np.asarray(abs(u[i - 1] - t) < abs(u[i] - t), int)
            assert max(abs(u[i] - t)) < 1.0e-5
            ids = a["CADENCENO"][good][i]
    else:
        with file(v) as hd:
            a = hd[1].data
            z = np.column_stack(
                [a[c].astype(float) for c in ("PDCSAP_FLUX", "SAP_FLUX")]
            )
            good = np.isfinite(z).all(1) & np.isfinite(a["TIME"]) & (a["QUALITY"] == 0)
            t = a["TIME"][good].astype(float)
            ids = a["CADENCENO"][good]
            y = (
                ((z[good] / np.median(z[good], axis=0) - 1) * 1e6)
                .astype("f4")
                .astype(float)
            )
    assert np.all(np.diff(ids) > 0)
    curves = [y]
    names = ["199574208"]
    for r in refs:
        with file(r) as h:
            assert (
                int(r["cam"]) == h[0].header["CAMERA"]
                and int(r["ccd"]) == h[0].header["CCD"]
            )
            a = h[1].data
            z = np.column_stack(
                [a[c].astype(float) for c in ("PDCSAP_FLUX", "SAP_FLUX")]
            )
            ok = (a["QUALITY"] == 0) & np.isfinite(z).all(1)
            if ok.sum() < 500:
                continue
            z = (z / np.median(z[ok], axis=0) - 1) * 1e6
            _, i, j = np.intersect1d(ids, a["CADENCENO"][ok], return_indices=True)
            b = np.full_like(y, np.nan)
            b[i] = z[ok][j]
            curves.append(b)
            names.append(r["tic"])
    return t, names, np.array(curves)


def extract(x, y, z):
    # Same local baseline and mask in every aperture and column.
    ok = np.isfinite(y) & (abs(x) < 130)
    side = ok & (abs(x) > 41) & (z < 1)
    core = ok & (z > 800)
    if core.sum() < 12 or side.sum() < 24:
        return
    design = np.column_stack([np.ones(len(x)), x / 80])
    sel = side.copy()
    for _ in range(4):
        if sel.sum() < 18:
            return
        err = y - design @ np.linalg.lstsq(design[sel], y[sel], rcond=None)[0]
        sigma = max(25, mad(err[sel], scale="normal"))
        sel = side & (abs(err) < 4.5 * sigma)
    return -err[core].mean(), err, sigma, core


def run():
    files = source("cmcontrolfiles.csv")
    model = source("cmshape.csv")[0]
    from cmvalidate import predict

    forecasts = [
        event for cycle in visits().values() for event in predict(model, cycle)
    ]
    out = []
    diff = []
    for s, n in sorted(visits().items()):
        refs = [r for r in files if int(r["sector"]) == s]
        t, names, y = samples(s, refs)
        for r in forecasts:
            if (r["key"], r["way"], int(r["cycle"])) != ("sap", "1", n):
                continue
            u = float(r["peak"])
            use = (abs(t - u) < 130 / 1440) & (
                abs((t - ep + pb / 4) % (pb / 2) - pb / 4) > 0.047
            )
            x = (t[use] - u) * 1440
            z = profile(t[use], 2.0, model)
            for j, col in enumerate(("pdc", "sap")):
                cfg = dict(sector=s, star=r["star"], column=col, peak=u)
                controls = []
                dep = []
                for k, tic in enumerate(names):
                    v = extract(x, y[k, use, j], z)
                    if v is None:
                        assert k != 0
                        continue
                    a, b, sig, c = v
                    out.append(dict(**cfg, tic=tic, drop=a, noise=sig, core=sum(c)))
                    if k == 0:
                        main = a
                        good = c
                    else:
                        controls.append(b)
                        dep.append(a)
                count = np.isfinite(controls).sum(0)
                keep = good & (count >= 3)
                assert len(dep) >= 3 and sum(keep) >= 12
                common = -np.nanmedian(np.array(controls)[:, keep], axis=0).mean()
                diff.append(
                    dict(
                        **cfg,
                        n=len(dep),
                        main=main,
                        reference=common,
                        median=np.median(dep),
                        corrected=main - common,
                        rank=1 + sum(np.array(dep) >= main),
                        used=sum(keep),
                        core=sum(good),
                    )
                )
        print(s, len(names) - 1, flush=True)
    assert len(diff) == 56
    write("cmcontrol.csv", diff)
    write("cmcontrolall.csv", out)
    summary(diff)


def summary(data):
    for col in ("pdc", "sap"):
        r = [v for v in data if v["column"] == col]
        main, typ, ref, net, rank = np.array(
            [
                [float(v[k]) for v in r]
                for k in ("main", "median", "reference", "corrected", "rank")
            ]
        )
        print(
            col,
            len(r),
            np.round([np.median(v) for v in (main, typ, ref, net)]),
            sum(net > 0),
            sum(rank == 1),
            sum(ref > 0),
        )
        for v in r:
            if int(v["sector"]) == 56:
                print(
                    56,
                    v["star"],
                    *[
                        round(float(v[k]))
                        for k in ("main", "reference", "corrected", "rank")
                    ],
                )


if __name__ == "__main__":
    if "--index" in sys.argv:
        index()
    elif "--summary" in sys.argv:
        summary(source("cmcontrol.csv"))
    else:
        run()
