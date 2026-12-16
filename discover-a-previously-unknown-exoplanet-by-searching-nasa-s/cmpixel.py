"""Use the binary's own eclipses to locate the missing light in the TESS pixel stamps."""

from cmwindow import ep, pb, source, write, np, fits, Path
from cmextra import pixels
from cmgaia import coords, get
from astropy.wcs import WCS
from scipy.ndimage import shift
import sys, hashlib

held = [76, 78, 79, 82, 83, 84, 85]
targets = [1431176943768690816, 1431176943768691328, 1431176943768690560]


def stamp(s, include_reserve=False):
    file = pixels(s, include_reserve)
    with fits.open(file) as h:
        wcs = WCS(h[2].header)
        a = h[1].data
        good = (a["QUALITY"] == 0) & np.isfinite(a["TIME"])
        t = a["TIME"][good].astype(float)
        pix = a["FLUX"][good].astype(float)
        err = a["FLUX_ERR"][good].astype(float)
        pointing = np.column_stack(
            [a[k][good] for k in ["POS_CORR1", "POS_CORR2"]]
        ).astype(float)
        sap = (h[2].data & 2) > 0
    field = {int(r["source_id"]): r for r in get(4)}
    year = 2000 + (2457000 + np.median(t) - 2451545) / 365.25
    sky = np.array([coords(field[j], year) for j in targets])
    xy = wcs.all_world2pix(sky, 0)
    iy, ix = np.indices(sap.shape)
    xx, yy = ix - xy[0, 0], iy - xy[0, 1]
    d = np.hypot(xx, yy)
    disc = d < 2.65
    finite = (
        np.isfinite(pointing).all(1)
        & np.isfinite(pix[:, disc]).all(1)
        & np.isfinite(err[:, disc]).all(1)
    )
    outside = np.abs((t - ep + pb * 0.25) % (pb * 0.5) - pb * 0.25)
    primary = np.abs((t - ep + pb * 0.5) % pb - pb * 0.5)
    deep = finite & (primary < 0.008)
    flat = finite & (outside > 0.06)
    assert deep.sum() >= 30
    template = np.median(pix[flat], axis=0) - np.median(pix[deep], axis=0)
    flux = template.sum()
    template /= flux
    # Set the coordinate origin to the position of the known stellar eclipses.
    matrix = wcs.pixel_scale_matrix * 3600
    dx, dy = (matrix @ np.array([xx.ravel(), yy.ravel()])).reshape((2,) + xx.shape)
    P = np.array([np.ones_like(dx), dx, dy]) * disc
    A = np.einsum("ijk,jk->i", P, template)
    P[1:] -= P[:1] * (A[1:] / A[0])[:, None, None]
    src = np.asarray(
        [
            shift(template, (y, x), order=1, mode="constant", cval=0)
            for x, y in xy - xy[0]
        ]
    )
    shifted = np.einsum("ijk,ljk->li", P, src)
    shifted /= shifted[:, :1]
    scale = np.median(pix[flat][:, disc].sum(1))
    radii = np.array([d < 1.05, d < 1.8, disc, sap, d < 3.5])
    rates = np.array([np.median(pix[flat][:, m].sum(1)) for m in radii])
    return locals()


def estimate(H, row, delta, correct):
    t, pnt, ok = H["t"], H["pointing"], H["finite"]
    minute = (t - float(row["center"]) - delta) * 1440
    half = float(row["minutes"]) / 2
    choose = ok & (H["outside"] > 0.047) & (abs(minute) < max(4 * half, 130))
    core = choose & (abs(minute) < half)
    side = choose & (abs(minute) > 1.25 * half + 1)
    if min(core.sum(), side.sum()) < 15:
        return
    use = core | side
    t0 = minute[use] / 100
    variables = [np.ones(use.sum()), t0]
    if correct:
        variables.extend((pnt[use] - np.mean(pnt[use], axis=0)).T)
    variables.append(-core[use].astype(float))
    X = np.array(variables).T
    q = np.linalg.pinv(X)[-1]
    if q @ q > 0.32:
        return
    img = np.einsum("i,ijk->jk", q, H["pix"][use])
    var = np.einsum("i,ijk->jk", q * q, H["err"][use] ** 2)
    ppm = 1.0e6 / H["scale"]

    def parts(model):
        return np.einsum("ijk,jk->i", H["P"], model)

    sig = np.sqrt(np.einsum("ijk,jk->i", H["P"] ** 2, var)) * ppm
    depth, mx, my = parts(img) * ppm
    dots = np.array([img[m].sum() for m in H["radii"]]) / H["rates"] * 1e6
    record = dict(
        sector=row["sector"],
        star=row["star"],
        pointing=int(correct),
        shift=round(delta / pb),
        inside=core.sum(),
        side=side.sum(),
        depth=depth,
        east=mx,
        north=my,
        sig_d=sig[0],
        sig_e=sig[1],
        sig_n=sig[2],
        inner=dots[0],
        mid=dots[1],
        sap=dots[3],
        wide=dots[4],
        wd_e=H["shifted"][1, 1],
        wd_n=H["shifted"][1, 2],
        faint_e=H["shifted"][2, 1],
        faint_n=H["shifted"][2, 2],
    )
    return record, img * ppm, np.sqrt(var) * ppm


def calc(sectors):
    table = source("cmwindow.csv")
    out = []
    cells = []
    files = []
    for s in sectors:
        H = stamp(s)
        print(s, np.round(H["xy"], 3).tolist(), np.round(H["shifted"], 2).tolist())
        files.append(
            dict(
                sector=s,
                name=H["file"].name,
                sha=hashlib.sha256(H["file"].read_bytes()).hexdigest(),
            )
        )
        for row in table:
            if int(row["sector"]) != s:
                continue
            for step in range(-22, 23):
                for point in [False, True]:
                    r = estimate(H, row, pb * step, point)
                    if r is None:
                        continue
                    d, img, unc = r
                    out.append(d)
                    if point and not step:
                        print(
                            "core",
                            row["star"],
                            np.round(
                                [
                                    d[k]
                                    for k in ["depth", "sig_d", "inner", "sap", "wide"]
                                ],
                                1,
                            ),
                        )
                        for y, x in zip(*np.where(H["disc"])):
                            cells.append(
                                dict(
                                    sector=s,
                                    star=row["star"],
                                    col=x,
                                    row=y,
                                    drop=img[y, x],
                                    error=unc[y, x],
                                    binary=H["template"][y, x],
                                    wd=H["src"][1, y, x],
                                    faint=H["src"][2, y, x],
                                )
                            )
    write("cmpixel.csv", out)
    write("cmimages.csv", cells)
    write("cmpixel_files.csv", files)


if __name__ == "__main__":
    calc([int(k) for k in sys.argv[1:]] or held)
