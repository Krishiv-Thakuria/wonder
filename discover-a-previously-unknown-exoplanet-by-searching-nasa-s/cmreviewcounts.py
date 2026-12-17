"""Re-extract two-minute detector counts using deep stellar eclipses for a source template."""

from cmreview import read, np, local, score, hashlib, Path, csv, mad, urlopen
from cmquick import sample, windows, BINARY, ECLIPSE
from astropy.io import fits

sectors = [26, 56, 76, 78, 79, 82, 83, 84, 85]


def save(name, a):
    with open(name, "w", newline="") as fp:
        w = csv.DictWriter(fp, a[0].keys())
        w.writeheader()
        w.writerows(a)


def data(s):
    if (
        Path("cmreviewpixels.csv").exists()
        or Path(__file__).with_name("cmreviewpixels.csv").exists()
    ):
        r = next(r for r in read("cmreviewpixels.csv") if int(r["sector"]) == s)
        f = Path(r["file"])
        if not f.exists():
            with urlopen(
                f"https://stpubdata.s3.amazonaws.com/tess/public/tid/s{s:04}/0000/0001/9957/4208/{f}",
                timeout=150,
            ) as response:
                b = response.read()
            assert hashlib.sha256(b).hexdigest() == r["sha"]
            with f.open("xb") as out:
                out.write(b)
        assert hashlib.sha256(f.read_bytes()).hexdigest() == r["sha"]
    else:
        f = next(Path(".").glob(f"tess*-s{s:04}-0000000199574208-*_tp.fits"))
    with fits.open(f) as hd:
        assert hd[0].header["TICID"] == 199574208
        h = hd[1].data
        ok = (h["QUALITY"] == 0) & np.isfinite(h["TIME"])
        t = h["TIME"][ok].astype(float)
        a = h["RAW_CNTS"][ok].astype(float)
        ap = (hd[2].data & 2) > 0
        cal = h["FLUX"][ok].astype(float)[:, ap].sum(1)
        dx = np.stack(
            [h[k][ok].astype(float) for k in ["POS_CORR1", "POS_CORR2"]], axis=1
        )
    good = np.isfinite(cal) & (a > 0).all((1, 2)) & np.isfinite(dx).all(1)
    t, a, cal, dx = t[good], a[good], cal[good], dx[good]
    assert len(t) > 3000
    # Keep whole conjunction days out of the determination of the source profile.
    dt = abs(
        (t - 2318.6929101769497 + 27.93320342473216 / 2) % 27.93320342473216
        - 27.93320342473216 / 2
    )
    phase = abs((t - ECLIPSE + BINARY / 2) % BINARY - BINARY / 2)
    inside = (phase < 0.006) & (dt > 1.0)
    outside = (phase > 0.07) & (phase < 0.1) & (dt > 1.0)
    # Subtract each frame's scalar bias before constructing an eclipse image.
    a -= np.median(a, axis=(1, 2), keepdims=True)
    star = np.median(a[outside], axis=0) - np.median(a[inside], axis=0)
    Y, X = np.indices(ap.shape, dtype=float) - 5
    sky = np.array([np.ones_like(X), X, Y])
    edge = np.maximum(abs(X), abs(Y)) == 5
    star -= np.einsum(
        "i,ijk->jk", np.linalg.lstsq(sky[:, edge].T, star[edge], rcond=None)[0], sky
    )
    gy, gx = np.gradient(star)
    level = 1 - np.median(cal[inside]) / np.median(cal[outside])
    mask = (abs((t - ECLIPSE + BINARY / 4) % (BINARY / 2) - BINARY / 4) > 0.06) & (
        dt > 1
    )
    results = {}
    # All pixels, then eliminate the single pixel with the largest stellar signal.
    for k, keep in [("all", np.ones_like(ap)), ("drop", star < star.max())]:
        basis = np.array([star, *sky, gx, gy])
        weights = np.linalg.pinv(basis[:, keep].T)[0]
        z = a[:, keep] @ weights
        z = z - np.median(z[mask])
        raw = 1 + z * level
        # Fit small residual response to telescope pointing on other days only.
        train = mask & (abs(z) < 4 * mad(z[mask], scale="normal"))
        D = np.column_stack([np.ones(len(t)), dx - np.median(dx, axis=0)])
        coef = np.linalg.lstsq(D[train], raw[train] - 1, rcond=None)[0]
        results[k] = raw - D[:, 1:] @ coef[1:]
    info = dict(
        sector=s,
        file=f.name,
        sha=hashlib.sha256(f.read_bytes()).hexdigest(),
        inside=sum(inside),
        outside=sum(outside),
        n=len(t),
        scale=level,
    )
    return t, results, info


def run():
    manifest = []
    out = []
    problem = []
    for s in sectors:
        t, results, info = data(s)
        manifest.append(info)
        for method, y in results.items():
            if s == 26:
                for part in [1, 2]:
                    rows = [
                        r
                        for r in read("cmreviewdata.csv")
                        if int(r["sector"]) == s and int(r["part"]) == part
                    ]
                    times = np.array([float(r["time"]) for r in rows])
                    j = np.searchsorted(t, times)
                    np.testing.assert_allclose(t[j], times, rtol=0, atol=1e-6)
                    m = np.array([[float(r[k]) for k in list(r)[4:10]] for r in rows])
                    g = score(times, (y[j] - 1) * 1e6, m)
                    print(s, method, part, np.round(g, 1))
                    for name, v in zip(list(rows[0])[4:10], g):
                        problem.append(
                            dict(method=method, part=part, model=name, gain=v)
                        )
                continue
            spans = windows(t, s)
            sel = sample(t, y, spans, 0)
            ctrl = []
            for n in range(-28, 29):
                q = sample(t, y, spans, n)
                if len(q) == len(sel) == 2:
                    ctrl.append(np.mean([r["ppm"] for r in q]))
            rank = (
                1 + sum(v > np.mean([r["ppm"] for r in sel]) for v in ctrl)
                if ctrl
                else ""
            )
            for r in sel:
                out.append(
                    dict(sector=s, method=method, **r, rank=rank, dates=len(ctrl))
                )
            print(s, method, [round(r["ppm"]) for r in sel], rank, len(ctrl))
    save("cmreviewpixels.csv", manifest)
    save("cmreviewraw.csv", out)
    save("cmreviewraw26.csv", problem)


if __name__ == "__main__":
    run()
