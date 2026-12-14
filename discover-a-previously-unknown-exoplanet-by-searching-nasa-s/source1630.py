"""Two-star registration and event localization on TIC 317597583."""

from pixels6257 import load, fits_for, model, response, np, least_squares, write
from extras_source import points, config
from pathlib import Path
from astropy.time import Time
import csv, sys

base = Path(__file__).parent
key = "317597583"
center = (352.01667279087206, 75.55260208072333)
p, e, _ = config[key]
fs, masks = points(key)
clock = {
    "primary": (p, e, 2.4035 / 24),
    "half": (p, e + p / 2, 2.4035 / 24),
    "known": (masks[0][0], masks[0][1], masks[0][2] / 24),
}
names = ["2233231540491361408", "2233225664976100992", "2233231330034854656"]
xg, yg = np.meshgrid(np.arange(-22, 23), np.arange(-22, 23))
ng = xg.size


def locations(catalog, epoch):
    a = np.array(
        [
            [
                float(r["east"]),
                float(r["north"]),
                float(r["pmra"] or 0),
                float(r["pmdec"] or 0),
            ]
            for r in catalog
        ]
    )
    a -= a[0]
    return a[:, :2] + (epoch - 2016) / 1000 * a[:, 2:]


def register(z, x, y, med, m, sky):
    dx, dy = np.linalg.solve(m, sky.T)

    def cost(q):
        u, v, A, B, offset = q
        pred = (
            offset
            + A * model(z, x - u, y - v)
            + B * model(z, x - u - dx[ng + 2], y - v - dy[ng + 2])
        )
        return (pred - med) / np.sqrt(np.maximum(med, 0) + 150)

    tot = med.sum()
    fit = least_squares(
        cost,
        [0, 0, 0.86 * tot, 0.14 * tot, 0],
        loss="soft_l1",
        bounds=([-0.5, -0.5, 0, 0, -2000], [0.5, 0.5, 2 * tot, tot, 2000]),
        x_scale="jac",
    )
    u, v, A, B, offset = fit.x
    psf = (
        A * 1e-6 * model(z, x[None, :] - dx[:, None] - u, y[None, :] - dy[:, None] - v)
    )
    return psf, fit.x


def fit(catalog):
    stats = []
    rows = []
    for f in fs:
        name = f.replace("_lc.fits", "_tp.fits")
        a = load(name, "spoc", center)
        s, t, pos, flux, med, x, y, m = a
        epoch = Time(2457000 + np.median(t), format="jd", scale="tdb").jyear
        offsets = locations(catalog, epoch)
        coords = np.vstack([np.column_stack([xg.ravel(), yg.ravel()]), offsets])
        psf, reg = register(response(name, center), x, y, med, m, coords)
        vals = np.zeros((len(clock), 2, len(coords)))
        for label, n, loss, err in fits_for(a, clock, keepout=clock):
            w = 1 / np.maximum(err, 0.05 * np.median(err)) ** 2
            den = (psf**2) @ w - (psf @ w) ** 2 / w.sum()
            num = psf @ (w * (loss - w @ loss / w.sum()))
            vals[list(clock).index(label)] += np.stack([num, den])
            row = dict(
                sector=s,
                clock=label,
                cycle=n,
                reg_x=reg[0],
                reg_y=reg[1],
                wide_ratio=reg[3] / reg[2],
            )
            for j, k in enumerate(["bright", "faint", "wide"]):
                row[k] = num[ng + j] / den[ng + j]
                row[k + "_weight"] = den[ng + j]
            rows.append(row)
        stats.append(vals)
        print(s, round(reg[3] / reg[2], 3), flush=True)
    write("positions1630.csv", rows)
    return np.array(stats)


def summarize(a, catalog):
    out = []
    grid = []
    rng = np.random.default_rng(593874)
    for j, label in enumerate(clock):
        q = a[:, j]
        q = q[q[:, 1, ng] > 0]
        n, d = q.sum(0)
        score = np.maximum(n, 0) ** 2 / np.maximum(d, 1.0e-12)
        i = np.argmax(score[:ng])
        grid.extend(
            dict(clock=label, east=x, north=y, score=v)
            for x, y, v in zip(xg.flat, yg.flat, score[:ng])
        )
        b = rng.multinomial(len(q), np.ones(len(q)) / len(q), size=2000)
        u = b @ q[:, 0, :]
        v = b @ q[:, 1, :]
        z = np.maximum(u, 0) ** 2 / np.maximum(v, 1.0e-12)
        idx = z[:, :ng].argmax(axis=1)
        print(
            label,
            "peak",
            xg.flat[i],
            yg.flat[i],
            round(score[i], 2),
            "limits",
            np.percentile(xg.flat[idx], [2.5, 97.5]),
            np.percentile(yg.flat[idx], [2.5, 97.5]),
            flush=True,
        )
        for k, r in enumerate(catalog, ng):
            row = dict(
                clock=label,
                gaia=r["source_id"],
                score=score[k],
                depth=n[k] / d[k],
                se=np.std(u[:, k] / v[:, k]),
                beats_bright=sum(z[:, k] > z[:, ng]),
                beats_faint=sum(z[:, k] > z[:, ng + 1]),
                peak_east=xg.flat[i],
                peak_north=yg.flat[i],
                peak_score=score[i],
            )
            if k < ng + 3:
                print(
                    r["source_id"],
                    round(score[k], 2),
                    round(row["depth"], 1),
                    round(row["se"], 1),
                    row["beats_bright"],
                    row["beats_faint"],
                )
            out.append(row)
    write("map1630.csv", grid)
    write("compare1630.csv", out)


if __name__ == "__main__":
    if "--catalog" in sys.argv:
        from nearby54 import find
        from neighbors1438 import tic

        tic(int(key), *center, 163e-6, "1630")
        write("surroundings1630.csv", [v for v in find(key) if v["sep"] < 70])
    data = list(csv.DictReader((base / "surroundings1630.csv").open()))
    data.sort(
        key=lambda r: names.index(r["source_id"]) if r["source_id"] in names else 3
    )
    assert [r["source_id"] for r in data[:3]] == names
    summarize(fit(data), data)
