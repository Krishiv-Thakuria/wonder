"""Test source positions on target pixel files and full-frame cutouts."""

from prf1438 import response, model, np, Path, fits, WCS
from fold6257 import opts, fs, masks, write
from scipy.optimize import least_squares
import csv, sys

base = Path(__file__).parent
center = (293.32347912, 76.92169774)
h = next(csv.DictReader((base / "model6257.csv").open()))
p, e, d = [float(h[k]) for k in ("period", "btjd80", "duration")]
clocks = {"signal": (p, e, d / 24), "opposite": (p, e + p / 2, d / 24)}
for j, (per, ep, w) in enumerate(masks):
    clocks["toi" + str(j + 1)] = (per, ep, w / 24)
near = [
    v
    for v in csv.DictReader((base / "neighbors6257.csv").open())
    if float(v["separation"]) < 53
]
xx, yy = np.meshgrid(np.arange(-18, 19), np.arange(-18, 19))
ng = xx.size
grid = np.vstack(
    [
        np.column_stack([xx.ravel(), yy.ravel()]),
        np.array([[float(r["east"]), float(r["north"])] for r in near]),
    ]
)


def inputs():
    for f in fs:
        yield "spoc", Path(f.replace("_lc.fits", "_tp.fits"))
    for s in opts:
        yield "ffi", Path("cut6257_" + str(s) + ".fits")


def load(f, kind, pointing=center):
    with fits.open(f) as hd:
        w = WCS(hd[2].header)
        x, y = w.all_world2pix(*pointing, 0)
        m = w.pixel_scale_matrix * 3600
        a = hd[1].data
        s = int(hd[0].header["SECTOR"])
        t = a["TIME"].astype(float)
        u, v = a["POS_CORR1"].astype(float), a["POS_CORR2"].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t)
        if kind == "spoc":
            ok &= np.isfinite(u + v)
        t = t[ok]
        raw = a["FLUX"][ok].astype(float)
        pos = (
            np.column_stack([u[ok], v[ok]]) if kind == "spoc" else np.empty((len(t), 0))
        )
    j, i = np.indices(raw.shape[1:])
    r = np.hypot(i - x, j - y)
    sel = (r < 3.25) & (np.mean(np.isfinite(raw), axis=0) > 0.9)
    if kind == "ffi":
        bkg = np.nanmedian(raw[:, r > 4.0], axis=1)
        raw -= bkg[:, None, None]
    flux = raw[:, sel]
    med = np.nanmedian(flux, axis=0)
    if (
        not sel.any()
        or np.nansum(med[r[sel] < 1.8]) < 1000
        or np.count_nonzero(med) < 12
    ):
        return None
    return s, t, pos, flux, med, (i - x)[sel], (j - y)[sel], m


def templates(med, x, y, m, z, locations=grid):
    def cost(q):
        u, v, f, b = q
        return (med - f * model(z, x - u, y - v) - b) / np.sqrt(
            120 + np.maximum(med, 0)
        )

    s = med.sum()
    q = least_squares(
        cost,
        [0, 0, s, 0],
        loss="soft_l1",
        bounds=([-0.45, -0.45, 0, -500], [0.45, 0.45, 2 * s, 500]),
        x_scale="jac",
    )
    u, v, total, sky = q.x
    dx, dy = np.linalg.solve(m, locations.T)
    psf = (
        total
        * 1.0e-6
        * model(z, x[None, :] - u - dx[:, None], y[None, :] - v - dy[:, None])
    )
    return psf, q.x, np.median(abs(q.fun))


def fits_for(data, plans=clocks, inject=None, keepout=clocks):
    s, t, pos, flux, med, x, y, m = data
    dt = np.median(np.diff(t))
    for label, (per, ep, width) in plans.items():
        ok = np.isfinite(flux).all(1)
        for key, (pp, ee, dd) in keepout.items():
            if key == label or key == "opposite":
                continue
            ok &= abs((t - ee + pp / 2) % pp - pp / 2) > max(0.1, dd)
        for n in np.unique(np.rint((t - ep) / per).astype(int)):
            u = (t - ep - n * per) / width
            i = ok & (abs(u) < 2.3)
            v = u[i]
            if min(sum(v < -0.85), sum(v > 0.85), sum(abs(v) < 0.35)) < max(
                2, 0.3 * width / dt
            ):
                continue
            # Fit independent intercept, slope and optional archive pointing per pixel.
            shape = -np.clip((0.5 - abs(v)) / 0.14, 0, 1)
            X = np.column_stack([np.ones(len(v)), v, pos[i], shape])
            Y = flux[i]
            if inject is not None:
                Y = Y + shape[:, None] * inject[None, :]
            keep = np.ones(len(v), bool)
            for _ in range(3):
                coef = np.linalg.lstsq(X[keep], Y[keep], rcond=None)[0]
                resid = Y - X @ coef
                sig = np.maximum(1.0e-5, 1.4826 * np.median(abs(resid[keep]), axis=0))
                keep &= np.max(abs(resid) / sig, axis=1) < 8
            if keep.sum() < 0.9 * len(v) or np.linalg.matrix_rank(X[keep]) < X.shape[1]:
                continue
            err = sig * np.sqrt(np.linalg.pinv(X[keep].T @ X[keep])[-1, -1])
            yield label, n, coef[-1], err


def run(kind, f, cache):
    data = load(f, kind)
    if data is None:
        print("no source", kind, f, flush=True)
        return
    s, t, pos, flux, med, x, y, m = data
    psf, reg, scatter = templates(med, x, y, m, response(f, center))
    stats = np.zeros((len(clocks), 2, len(grid)))
    rows = []
    for label, n, loss, err in fits_for(data):
        w = 1 / np.maximum(err, 0.05 * np.median(err)) ** 2
        den = (psf**2) @ w - (psf @ w) ** 2 / w.sum()
        num = psf @ (w * (loss - (w @ loss) / w.sum()))
        k = list(clocks).index(label)
        stats[k, 0] += num
        stats[k, 1] += den
        r = dict(
            kind=kind,
            sector=s,
            label=label,
            cycle=n,
            reg_x=reg[0],
            reg_y=reg[1],
            scatter=scatter,
            target=num[ng] / den[ng],
            target_w=den[ng],
            near=num[ng + 1] / den[ng + 1],
            near_w=den[ng + 1],
        )
        for rad in [1.4, 2.1, 3.0]:
            a = np.hypot(x, y) < rad
            r["ppm_" + str(rad)] = 1.0e6 * loss[a].sum() / med[a].sum()
        rows.append(r)
    if rows:
        write(str(cache) + ".csv", rows)
        np.save(str(cache) + ".npy", stats)
    print(kind, s, len(rows), reg.round(2), flush=True)


def combine(paths):
    results = []
    allrows = []
    for g in ["spoc", "ffi", "both"]:
        src = [a for a in paths if g == "both" or g == a.name.split("-")[0]]
        if not src:
            continue
        rows = [r for a in src for r in csv.DictReader(open(str(a) + ".csv"))]
        if g == "both":
            allrows = rows
        data = np.stack([np.load(str(a) + ".npy") for a in src])
        for j, label in enumerate(clocks):
            vals = data[:, j]
            vals = vals[vals[:, 1, ng] > 0]
            if len(vals) < 2:
                continue
            rng = np.random.default_rng(625771)
            mult = rng.multinomial(
                len(vals), np.full(len(vals), 1 / len(vals)), size=2000
            )
            sim = (mult @ vals.reshape(len(vals), -1)).reshape(len(mult), 2, -1)
            num, den = vals.sum(0)
            sc = np.maximum(num, 0) ** 2 / den
            z = np.maximum(sim[:, 0], 0) ** 2 / sim[:, 1]
            loc = grid[np.argmax(z[:, :ng], axis=1)]
            best = grid[np.argmax(sc[:ng])]
            east, north = np.percentile(loc, [2.5, 97.5], axis=0).T
            b = [r for r in rows if r["label"] == label]
            print(
                g,
                label,
                len(b),
                best,
                sc[ng : ng + 2].round(2),
                round(np.mean(z[:, ng + 1] > z[:, ng]), 3),
                flush=True,
            )
            for i, star in enumerate(near):
                k = i + ng
                results.append(
                    dict(
                        group=g,
                        label=label,
                        tic=star["tic"],
                        sectors=len(vals),
                        events=len(b),
                        score=sc[k],
                        depth=num[k] / den[k],
                        sd=np.std(sim[:, 0, k] / sim[:, 1, k]),
                        wins=sum(z[:, k] > z[:, ng]),
                        peak_east=best[0],
                        peak_north=best[1],
                        e_low=east[0],
                        e_high=east[1],
                        n_low=north[0],
                        n_high=north[1],
                    )
                )
    if results:
        write("location6257.csv", results)
    if allrows:
        write("aperture6257.csv", allrows)


if __name__ == "__main__":
    folder = Path("pos6257")
    folder.mkdir(exist_ok=True)
    complete = []
    for kind, f in inputs():
        cache = folder / (kind + "-" + f.stem)
        if not Path(str(cache) + ".npy").exists():
            if "--partial" in sys.argv and not f.exists():
                continue
            run(kind, f, cache)
        if Path(str(cache) + ".npy").exists():
            complete.append(cache)
    combine(complete)
