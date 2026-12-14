"""Disentangle the integer multiples of the 1.049-day clock using training dates only."""

from pixels6257 import fits_for, response, templates, load, np, Path, write
from retry54 import copy
from choose109 import read, sector, base
from neighbors1438 import tic
from astropy.time import Time
import sys, json

main = "307210830"
other = "307210845"
pt = 1.04918
et = 1354.72
clocks = {
    "short": (pt, et, 1.43256 / 24),
    "secondary": (pt, et + pt / 2, 1.12352 / 24),
    "b": (2.253106161749305, 1354.907237, 0.994 / 24),
    "c": (3.6906758578021837, 3688.70837, 1.107 / 24),
    "d": (7.4507305, 3039.154503, 0.86 / 24),
}
r = next(a for a in read(base / "sample109.csv") if a["tic"] == main)
files = [
    f.replace("_lc.fits", "_tp.fits")
    for f in r["train"].split()
    if sector(f) in [9, 39, 89]
]
assert len(files) == 3 and not set(files) & set(
    f.replace("_lc.fits", "_tp.fits") for f in r["test"].split()
)


def retrieve():
    tic(int(main), 124.53286, -68.314466, 0.0002, "175")
    data = json.loads(Path("cone175.json").read_text())["data"]
    rows = []
    for k in (main, other):
        v = next(v for v in data if str(v["ID"]) == k)
        rows.append(
            {a: v[a] for a in ["ID", "ra", "dec", "pmRA", "pmDEC", "GAIA", "Tmag"]}
        )
    write("pair175.csv", rows)
    for f in files:
        copy(f)


def project(stars, year):
    ra, dec = map(float, [stars[0]["ra"], stars[0]["dec"]])
    data = []
    for v in stars:
        x = (
            3600 * (float(v["ra"]) - ra) * np.cos(np.deg2rad(dec))
            + (year - 2000) * float(v["pmRA"]) / 1000
        )
        y = 3600 * (float(v["dec"]) - dec) + (year - 2000) * float(v["pmDEC"]) / 1000
        data.append(np.array([x, y]))
    return data[1] - data[0]


def run():
    stars = read(base / "pair175.csv")
    xx, yy = np.meshgrid(np.arange(-30, 56, 2), np.arange(-65, 31, 2))
    size = xx.size
    center = tuple(float(stars[0][k]) for k in ("ra", "dec"))
    allq = []
    obs = []
    for f in files:
        data = load(f, "spoc", center)
        s, t, pos, flux, med, x, y, m = data
        year = Time(2457000 + np.median(t), format="jd", scale="tdb").jyear
        delta = project(stars, year)
        grid = np.vstack([np.column_stack([xx.ravel(), yy.ravel()]), [0, 0], delta])
        psf, reg, scatter = templates(med, x, y, m, response(f, center), grid)
        q = np.zeros((len(clocks), 2, len(grid)))
        for label, n, loss, err in fits_for(data, clocks, keepout=clocks):
            w = 1 / np.maximum(err, 0.05 * np.median(err)) ** 2
            den = (psf**2) @ w - (psf @ w) ** 2 / w.sum()
            num = psf @ (w * (loss - w @ loss / w.sum()))
            q[list(clocks).index(label)] += np.stack([num, den])
            # Simultaneous signed amplitudes of the two responses plus uniform background.
            X = np.column_stack([psf[-2:].T, np.ones(len(w))])
            coeff = np.linalg.lstsq(
                X * np.sqrt(w[:, None]), loss * np.sqrt(w), rcond=None
            )[0]
            obs.append(
                dict(
                    sector=s,
                    label=label,
                    n=n,
                    target=coeff[0],
                    near=coeff[1],
                    east=delta[0],
                    north=delta[1],
                )
            )
        print(s, delta, reg, flush=True)
        allq.append(q)
    write("events175.csv", obs)
    out = []
    maps = []
    for s, q in zip(
        [sector(f) for f in files] + ["all"], allq + [np.sum(allq, axis=0)]
    ):
        for j, label in enumerate(clocks):
            n, d = q[j]
            if d[-1] <= 0:
                continue
            score = np.maximum(n, 0) ** 2 / np.maximum(d, 1e-10)
            i = np.argmax(score[:size])
            z = np.array(
                [
                    [r["target"], r["near"]]
                    for r in obs
                    if r["label"] == label and s in ("all", r["sector"])
                ]
            )
            se = (
                z.std(0, ddof=1) / len(z) ** 0.5
                if len(z) > 1
                else np.array([None, None])
            )
            v = dict(
                sector=s,
                label=label,
                n=len(z),
                bright=score[-2],
                faint=score[-1],
                best=score[i],
                east=xx.flat[i],
                north=yy.flat[i],
                target_ppm=z[:, 0].mean(),
                target_se=se[0],
                neighbor_ppm=z[:, 1].mean(),
                neighbor_se=se[1],
            )
            out.append(v)
            print(
                s,
                label,
                len(z),
                v["east"],
                v["north"],
                round(v["bright"], 2),
                round(v["faint"], 2),
                flush=True,
            )
            if s == "all":
                maps.extend(
                    dict(label=label, east=x, north=y, score=val)
                    for x, y, val in zip(xx.flat, yy.flat, score[:size])
                )
    write("where175.csv", out)
    write("grid175.csv", maps)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        retrieve()
    run()
