"""Estimate the optical contamination from measured colors and passband responses."""

from pathlib import Path
import sys, time
import numpy as np
from scipy.optimize import least_squares
from scipy.interpolate import interp1d
from astropy.io.votable import parse
from astropy.coordinates import SkyCoord
from astropy import units as u
import requests
from beatlist import read, write


def fetch():
    profiles = []
    for b, k in {
        **{v: "PAN-STARRS/PS1." + v for v in "grizy"},
        "tess": "TESS/TESS.Red",
    }.items():
        path = Path(b + ".xml")
        if not path.exists():
            time.sleep(5)
            r = requests.get(
                "https://svo2.cab.inta-csic.es/theory/fps/fps.php",
                params=dict(ID=k),
                timeout=90,
            )
            r.raise_for_status()
            assert b"<TABLE" in r.content
            path.write_bytes(r.content)
        tab = parse(path).get_first_table()
        meta = {q.name: q.value for q in tab.params}
        assert meta["filterID"] == k
        for lam, through in tab.array:
            profiles.append(
                dict(
                    band=b,
                    wave=lam,
                    transmission=through,
                    pivot=meta["WavelengthPivot"],
                    zero=meta["ZeroPoint"],
                    sensor=meta["DetectorType"],
                )
            )
    write("bandcurves.csv", profiles)


def getbands():
    v = read("bandcurves.csv")
    result = {}
    for key in list("grizy") + ["tess"]:
        z = [r for r in v if r["band"] == key]
        result[key] = dict(
            pivot=float(z[0]["pivot"]),
            zero=float(z[0]["zero"]),
            wave=np.array([float(r["wave"]) for r in z]),
            tr=np.array([float(r["transmission"]) for r in z]),
        )
    return result


def average(band, model, power):
    wave = band["wave"]
    w = band["tr"] * wave ** (-float(power))
    return np.trapezoid(w * model(wave), wave) / np.trapezoid(w, wave)


def interp_flux(bands, keys, f, mode):
    pivots = np.array([bands[x]["pivot"] for x in keys])
    x = np.log(pivots)

    def fn(v):
        if mode == "constant":
            return lambda wave: np.exp(np.interp(np.log(wave), x, v))
        fit = interp1d(x, v, fill_value="extrapolate")
        return lambda wave: np.exp(fit(np.log(wave)))

    def error(v):
        model = fn(v)
        return np.log([average(bands[k], model, 1) for k in keys]) - np.log(f)

    sol = least_squares(error, np.log(f))
    assert max(abs(sol.fun)) < 1e-6
    return fn(sol.x)


def budget(q, d):
    return d * (1 + q) / q


def run():
    v = getbands()
    coords = {r["source_id"]: r for r in read("dr4source.csv")}
    gaia = {r["source_id"]: r for r in read("dr4colors.csv")}
    results = []
    for tag, ppm in [("1438", 107), ("6257", 215)]:
        a, b = read("neighbors" + tag + ".csv")[:2]
        ref = float(a["tmag"])
        g = coords[b["gaia"]]
        (r,) = read("psmean" + tag + ".csv")
        t = SkyCoord(float(g["ra"]), float(g["dec"]), unit="deg")
        p = SkyCoord(float(r["raMean"]), float(r["decMean"]), unit="deg")
        dist = t.separation(p).to_value(u.arcsec)
        assert dist < 0.3

        def record(method, q):
            results.append(
                dict(
                    toi=tag,
                    ps_offset=dist,
                    method=method,
                    ppm=ppm,
                    host_T=ref,
                    companion_T_equiv=ref - 2.5 * np.log10(q),
                    ratio=q,
                    loss_percent=100 * budget(q, ppm / 1e6),
                )
            )
            print(
                tag,
                method,
                round(results[-1]["companion_T_equiv"], 3),
                round(results[-1]["loss_percent"], 2),
            )

        record("TIC", float(b["flux_ratio"]))
        drp = float(gaia[b["gaia"]]["phot_rp_mean_mag"]) - float(
            gaia[a["gaia"]]["phot_rp_mean_mag"]
        )
        record("Gaia_RP_proxy", 10 ** (-0.4 * drp))
        keys = [k for k in "grizy" if float(r[k + "MeanPSFMag"]) > 0]
        f = 3631 * 10 ** (-0.4 * np.array([float(r[k + "MeanPSFMag"]) for k in keys]))
        for mode in ["constant", "slope"]:
            model = interp_flux(v, keys, f, mode)
            for name, zero, power in [("SVO", v["tess"]["zero"], 2), ("MIT", 2416, 1)]:
                jf = average(v["tess"], model, power)
                record(name + "_" + mode, jf / (zero * 10 ** (-0.4 * ref)))
        if len(keys) > 2:
            model = interp_flux(
                v, ["i", "y"], np.array([f[keys.index(k)] for k in ["i", "y"]]), "slope"
            )
            record(
                "iy_only",
                average(v["tess"], model, 2) / (v["tess"]["zero"] * 10 ** (-0.4 * ref)),
            )
    write("dr4dilution.csv", results)


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
    else:
        run()
