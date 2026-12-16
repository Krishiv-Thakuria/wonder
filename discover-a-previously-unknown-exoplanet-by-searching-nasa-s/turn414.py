"""Check for aliases of rapid variability in Kepler-414 and Kepler-136. All fits use training dates."""

from turnsearch import np, light, source, fields, portion, write, Path, sys
from suncheck import parts, summarize
from cblist import gzip, csv, coords, find, SkyCoord
from astropy.timeseries import LombScargle
from scipy.optimize import minimize_scalar

tagname = "turn136" if "--136" in sys.argv else "turn414"
kic = "7050989" if tagname == "turn136" else "10878263"


def catalog(f):
    with gzip.open(find("cbeb.csv.gz"), "rt") as fobj:
        rows = [v for v in csv.DictReader(fobj) if float(v["RA"]) > 0]
    star = next(v for v in source("turnkois.csv") if v["kepid"] == kic)
    delta = (
        SkyCoord(float(star["ra"]), float(star["dec"]), unit="deg")
        .separation(coords(rows, "RA", "DEC"))
        .arcsec
    )
    ratio = np.array([float(v["period"]) * f for v in rows])
    print(len(rows), "nearest arcsec", min(delta), "at ratio", ratio[delta.argmin()])
    ix = np.argsort(delta)
    pool = []
    for i in ix:
        if (
            i == ix[0]
            or delta[i] < 600
            or abs(ratio[i] - 1) < 0.0005
            or abs(ratio[i] - 2) < 0.001
        ):
            pool.append(
                dict(
                    kic=rows[i]["#KIC"],
                    p=rows[i]["period"],
                    arcsec=delta[i],
                    ratio=ratio[i],
                )
            )
    write(tagname + "eb.csv", pool)
    print("binary neighbors", pool[:3])


def waves(t, f):
    phi = 2 * np.pi * f * (t - 800)
    return np.column_stack([np.sin(phi), np.cos(phi)])


def summary(a, r):
    if len(a) < 2:
        return -1.0e6
    m, q = parts(a, r, int(r["sign"]))
    return summarize(m)["stat"]


def run(test):
    if test:
        table = source(tagname + "train.csv")
        a = light(kic, fields("check")[kic])
    else:
        forecasts = (
            source("turnpred.csv")
            if Path("turnpred.csv").exists()
            else source("turnfirst.csv")
        )
        table = [v for v in forecasts if v["kic"] == kic]
        a = light(kic, fields("train")[kic])
        t = np.concatenate([v[1] for v in a])
        y = np.vstack([v[2] for v in a])
        ls = LombScargle(t, y[:, 0])
        freq, h = ls.autopower(
            minimum_frequency=0.05,
            maximum_frequency=23.9,
            samples_per_peak=5,
            method="fast",
        )
        u = freq[np.argmax(h)]
        f = minimize_scalar(
            lambda v: -ls.power(v, method="cython"),
            bounds=[u - 0.0003, u + 0.0003],
            method="bounded",
            options=dict(xatol=1.0e-10),
        ).x
        print("frequency", f, 1 / f)
        catalog(f)
        phase = np.rint((t - 800) * f * 48).astype(int) % 48
        write(
            tagname + "shape.csv",
            [
                dict(
                    phase=i / 48,
                    n=sum(phase == i),
                    pdc=y[phase == i, 0].mean(),
                    sap=y[phase == i, 1].mean(),
                )
                for i in range(48)
            ],
        )
    out = []
    for r in table:
        period, e, d = map(float, [r["p"], r["e"], r["width"]])
        if not test:
            keep = abs((t - e + 0.5 * period) % period - 0.5 * period) > 1.6 * d
            sub = LombScargle(t[keep], y[keep, 0])
            rate = minimize_scalar(
                lambda v: -sub.power(v, method="cython"),
                bounds=[f - 0.0004, f + 0.0004],
                method="bounded",
                options=dict(xatol=1e-10),
            ).x
            coeff = np.linalg.lstsq(waves(t[keep], rate), y[keep], rcond=None)[0]
            tag = {v: r[v] for v in ["kic", "mode", "sign", "rank", "p", "e", "width"]}
            rec = dict(
                **tag,
                frequency=rate,
                multiple=rate * period,
                sin_c=coeff[0, 0],
                sin_r=coeff[0, 1],
                cos_c=coeff[1, 0],
                cos_r=coeff[1, 1],
            )
        else:
            rec = r.copy()
            rate = float(rec["frequency"])
            coeff = np.array(
                [float(r[w]) for w in ["sin_c", "sin_r", "cos_c", "cos_r"]]
            ).reshape(2, 2)
        q = portion(a, r["mode"])
        clean = [(j, t1, y1 - waves(t1, rate) @ coeff, sig) for j, t1, y1, sig in q]
        pre = summary(q, r)
        post = summary(clean, r)
        if not test:
            np.testing.assert_allclose(pre, float(r["stat"]), atol=1e-4)
        if r["mode"] == "whole":
            print(
                r["rank"],
                r["sign"],
                round(rate * period, 5),
                round(pre, 2),
                round(post, 2),
            )
        rec.update(
            {
                ("test" if test else "train") + name: v
                for name, v in [("before", pre), ("after", post)]
            }
        )
        out.append(rec)
    write(tagname + ("check" if test else "train") + ".csv", out)


if __name__ == "__main__":
    run("--check" in sys.argv)
