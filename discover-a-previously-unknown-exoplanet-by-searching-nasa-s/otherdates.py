"""Coverage audit on two leads. No unobserved date counts as a negative transit."""

from beatlist import read, write, Path
from astropy.coordinates import SkyCoord
from astropy.time import Time
import numpy as np
import requests, time, sys

leads = {
    1438: (229650439, 280.923772, 74.93784),
    6257: (237204346, 293.323479, 76.921698),
}


def fetch():
    def get(f, url, params):
        if Path(f).exists():
            return
        time.sleep(3)
        r = requests.get(url, params=params, timeout=100)
        r.raise_for_status()
        assert b"," in r.content[:300] and b"<html" not in r.content[:300]
        Path(f).write_bytes(r.content)

    gaia = "select source_id,ra,dec,has_epoch_photometry,phot_variable_flag,phot_g_n_obs,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag from gaiadr3.gaia_source where source_id in (2268101727131230464,2268101727130482304,2289861989958240384,2289861985663068160)"
    get(
        "epoch.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        dict(request="doQuery", lang="ADQL", format="csv", query=gaia),
    )
    for k, (tic, ra, dec) in leads.items():
        root = "https://exofop.ipac.caltech.edu/tess/"
        get(f"{k}.csv", root + "download_filelist.php", dict(id=tic, output="csv"))
        get(
            f"{k}ts.csv",
            root + "download_tseries.php",
            dict(target=f"TOI{k}", output="csv", sort="user"),
        )
        for table in ["kelttimeseries", "superwasptimeseries"]:
            q = f"select top 20 * from {table} where ra between {ra - 0.03} and {ra + 0.03} and dec between {dec - 0.007} and {dec + 0.007}"
            get(
                table + str(k) + ".csv",
                "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
                dict(request="doQuery", lang="ADQL", format="csv", query=q),
            )
    if not Path("cheops.csv").exists():
        from cheopssample import query

        query()


def extract():
    a = read("cheops.csv")
    coords = SkyCoord(
        *np.array([(r["ra_deg"], r["dec_deg"]) for r in a], float).T, unit="deg"
    )
    out = []
    for k, (tic, ra, dec) in leads.items():
        g = SkyCoord(ra, dec, unit="deg")
        d = coords.separation(g).deg
        phot = read(f"{k}ts.csv")
        epoch = [
            v
            for v in read("epoch.csv")
            if g.separation(
                SkyCoord(float(v["ra"]), float(v["dec"]), unit="deg")
            ).arcsec
            < 20
        ]
        files = read(str(k) + ".csv")
        assert all("File Name" in r for r in files) and len(epoch) == 2
        out.append(
            dict(
                toi=k,
                tic=tic,
                kelt=len(read(f"kelttimeseries{k}.csv")),
                wasp=len(read(f"superwasptimeseries{k}.csv")),
                cheops_fields=len(a),
                nearest_deg=min(d),
                gaia_epoch=sum(
                    v["has_epoch_photometry"].lower() == "true" for v in epoch
                ),
                exofop_files=len(files),
                time_series=len(phot),
                dates=" ".join(v["Obs Date"] for v in phot),
                minutes=" ".join(v["Obs Duration"] for v in phot),
            )
        )
    write("otherdates.csv", out)


def audit():
    for r in read("otherdates.csv"):
        print(
            r["toi"],
            "ground visits",
            r["time_series"],
            "Gaia epoch",
            r["gaia_epoch"],
            "KELT",
            r["kelt"],
            "SuperWASP",
            r["wasp"],
            "CHEOPS minimum degrees",
            round(float(r["nearest_deg"]), 2),
        )
        if r["toi"] == "1438":
            ref = read(Path(__file__).with_name("physical1438.csv"))
            p, e, h = [
                np.array([float(v[c]) for v in ref])
                for c in ("period", "btjd400", "hours")
            ]
            for date, mins in zip(r["dates"].split(), r["minutes"].split()):
                t = Time(date, scale="utc").tdb.jd - 2457000
                n = np.rint((t - e) / p)
                centers = (e + n * p - t) * 24
                # Allow any start on that date, a whole visit after it and 10 minutes of time correction.
                gap = (
                    np.minimum.reduce(
                        [
                            np.maximum(
                                -centers + j * p * 24,
                                centers - j * p * 24 - 24 - float(mins) / 60,
                            )
                            - h / 2
                            for j in (-1, 0, 1)
                        ]
                    )
                    - 1 / 6
                )
                print(
                    date,
                    "conservative clearance [h], central and 2.5th percentile",
                    round(gap[0], 2),
                    round(np.percentile(gap[1:], 2.5), 2),
                )


if __name__ == "__main__":
    if "--fetch" in sys.argv:
        fetch()
        extract()
    audit()
