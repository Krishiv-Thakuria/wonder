"""Differential forced photometry of faint neighbors in individual PS1 cutouts."""

import warnings
from astropy.wcs import WCS, FITSFixedWarning
from scipy.optimize import least_squares
from scipy.stats import median_abs_deviation
from warps import (
    source,
    selected,
    filename,
    phase,
    rows,
    base,
    np,
    Path,
    requests,
    time,
    fits,
    Time,
    write,
    sys,
)


def reference(host):
    s = source(host)
    cone = Path("ref" + host + ".csv")
    if not cone.exists():
        q = (
            "SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',"
            + s["ra"]
            + ","
            + s["dec"]
            + ",0.026)) ORDER BY phot_g_mean_mag"
        )
        time.sleep(3)
        res = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(request="doQuery", lang="ADQL", query=q, format="csv"),
            timeout=60,
        )
        res.raise_for_status()
        cone.write_text(res.text)
    stars = rows(cone)
    order = next(i for i, v in enumerate(stars) if s["source_id"] == v["source_id"])
    return s, stars, order


def positions(h, date, stars):
    ra, dec, pmra, pmdec = [
        np.array([float(r[k] or 0) for r in stars])
        for k in ("ra", "dec", "pmra", "pmdec")
    ]
    factor = (date.jyear - 2016.0) / 3.6e6
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=FITSFixedWarning)
        w = WCS(h)
    return np.array(
        w.all_world2pix(
            ra + factor * pmra / np.cos(np.deg2rad(dec)), dec + factor * pmdec, 0
        )
    ).T


def patch(a, pos, rad):
    x, y = pos
    i, j = int(round(x)), int(round(y))
    if not rad <= i < a.shape[1] - rad or not rad <= j < a.shape[0] - rad:
        return
    region = np.s_[j - rad : j + rad + 1, i - rad : i + rad + 1]
    v = a[region]
    b, c = np.mgrid[region]
    c, b = c - x, b - y
    use = np.isfinite(v) & (c * c + b * b <= rad * rad)
    if use.sum() < 0.83 * np.pi * rad * rad or not np.all(use[(c * c + b * b) < 10]):
        return
    return c[use], b[use], v[use].astype(float)


def estimate(a, pos):
    data = patch(a, pos, 11)
    if data is None:
        return
    x, y, v = data
    background = np.median(v)
    peak = v.max() - background
    if peak <= 0 or v.max() > 36000:
        return
    # Fit the local width and offset with a circular Moffat plus constant sky.
    z = (v - background) / peak

    def residual(p):
        dx, dy, b, height, sky = p
        return height * (1 + ((x - dx) ** 2 + (y - dy) ** 2) / b**2) ** -2.5 + sky - z

    f = least_squares(
        residual,
        [0, 0, 4.2, 1, 0],
        bounds=([-3, -3, 1.25, 0, -1], [3, 3, 11.0, 2, 1]),
        loss="soft_l1",
        f_scale=0.08,
    )
    if np.linalg.norm(f.x[:2]) > 2.4 or np.std(f.fun) > 0.17 or f.x[3] < 0.55:
        return
    return f.x[:3]


def evaluate(a, pos, b):
    patchdata = patch(a, pos, 13)
    if patchdata is None:
        return
    x, y, v = patchdata
    d2 = x * x + y * y
    psf = (1 + d2 / b**2) ** -2.5
    fields = [psf, x, y, np.ones(len(v)), x * x, y * y, x * y]
    # Pixel noise is correlated, so formal errors are only diagnostics.
    columns = [np.column_stack(fields[:4]), np.column_stack(fields)]
    out = []
    for X in columns:
        fit = np.linalg.lstsq(X, v, rcond=None)[0]
        residue = v - X @ fit
        scatter = median_abs_deviation(residue, scale="normal")
        keep = abs(residue) < max(4 * scatter, 0.2 * abs(fit[0]))
        if keep.sum() < 0.75 * len(keep):
            return
        fit = np.linalg.lstsq(X[keep], v[keep], rcond=None)[0]
        flux = fit[0] * np.pi * b**2 / 1.5
        out.append(flux)
    residual = v - X @ fit
    aperture = d2 < 25
    if aperture.sum() < 69:
        return
    ap = (residual + psf * fit[0])[aperture].sum()
    noise = median_abs_deviation(residual, scale="normal") / np.sqrt(np.sum(psf**2))
    return np.array([*out, ap, fit[0] / max(noise, 1e-6)])


def measure(r, ref):
    host = r["toi"]
    star, stars, target = ref
    file = filename(r)
    a, h = fits.getdata(file, header=True)
    t = Time(h["MJD-OBS"] + 0.5 * h["EXPTIME"] / 86400, format="mjd", scale="tai")
    pos = positions(h, t, stars)
    bt, dt, inside, fraction = phase(host, star, [dict(obsTime=t.mjd)])
    init = dict(
        toi=host,
        band=r["band"],
        name=file.name,
        mjd=round(t.mjd, 8),
        btjd=round(bt[0], 8),
        hours=round(dt[0], 4),
        in_transit=int(inside[0]),
        overlap=round(fraction[0], 4),
        finite=int(np.isfinite(a[255:265, 255:265]).sum()),
    )
    mag = np.array([float(x["phot_g_mean_mag"] or 99) for x in stars])
    distance = np.sqrt(((pos[:, None] - pos) ** 2).sum(-1))
    isolated = np.min(np.where(np.eye(len(pos)) > 0, 1.0e5, distance), axis=1) > 23
    # No use of either the primary or the putative eclipsing neighbor as a comparison.
    comp = np.flatnonzero(
        (mag > 13.5) & (mag < 18.5) & (distance[:, target] > 50) & isolated
    )
    refits = [v for i in comp if (v := estimate(a, pos[i])) is not None]
    if len(refits) < 3:
        return dict(**init, standards=len(refits), b="", target=0), []
    dx, dy, b = np.median(refits, axis=0)
    out = []
    for i in [target, *comp]:
        v = evaluate(a, pos[i] + [dx, dy], b)
        if v is None:
            continue
        out.append(
            dict(
                **init,
                source=stars[i]["source_id"],
                target=int(i == target),
                b=round(b, 4),
                plane=round(v[0], 3),
                quad=round(v[1], 3),
                ap=round(v[2], 3),
                sn=round(v[3], 3),
            )
        )
    return dict(
        **init,
        standards=len(refits),
        b=round(b, 4),
        target=sum(row["target"] for row in out),
    ), out


def differential(raw):
    out = []
    for test in raw:
        if not test["target"]:
            continue
        group = [
            v for v in raw if v["toi"] == test["toi"] and v["band"] == test["band"]
        ]
        ref = {
            v["source"]: v
            for v in group
            if v["name"] == test["name"] and v["target"] == 0 and v["sn"] > 20
        }
        for control in group:
            if (
                not control["target"]
                or control["overlap"] >= 0.05
                or control["name"] == test["name"]
            ):
                continue
            comp = [
                v
                for v in group
                if v["name"] == control["name"] and v["source"] in ref and v["sn"] > 20
            ]
            if len(comp) < 3:
                continue
            result = dict(
                toi=test["toi"],
                band=test["band"],
                test=test["name"],
                other=control["name"],
                hours=test["hours"],
                overlap=test["overlap"],
                other_mjd=control["mjd"],
                n=len(comp),
            )
            for k in ["plane", "quad", "ap"]:
                ratio = [
                    ref[v["source"]][k] / v[k]
                    for v in comp
                    if v[k] > 0 and ref[v["source"]][k] > 0
                ]
                if len(ratio) < 3:
                    break
                if control[k] == 0:
                    break
                result[k] = round(1 - test[k] / control[k] / np.median(ratio), 6)
                if k == "quad":
                    result["scatter"] = round(
                        median_abs_deviation(ratio, scale="normal") / np.median(ratio),
                        5,
                    )
            if "ap" in result:
                out.append(result)
    return out


if __name__ == "__main__":
    refs = {k: reference(k) for k in ["1438", "1630"]}
    exposures = []
    raw = []
    for r in selected(
        rows((Path() if Path("warplist.csv").exists() else base) / "warplist.csv")
    ):
        if not filename(r).exists() and "--partial" in sys.argv:
            continue
        exp, vals = measure(r, refs[r["toi"]])
        exposures.append(exp)
        raw.extend(vals)
    write("ps1stamps.csv", exposures)
    write("ps1stars.csv", raw)
    pairs = differential(raw)
    if pairs:
        write("ps1ratios.csv", pairs)
    for t in exposures:
        if t["overlap"] <= 0.05:
            continue
        ctrl = [v for v in pairs if v["test"] == t["name"]]
        value = (
            [round(np.median([r[k] for r in ctrl]), 4) for k in ["quad", "plane", "ap"]]
            if ctrl
            else []
        )
        print(
            t["toi"],
            t["band"],
            t["mjd"],
            t["hours"],
            t["overlap"],
            t["finite"],
            t["standards"],
            t["target"],
            len(ctrl),
            value,
        )
