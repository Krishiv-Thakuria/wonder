"""Fetch camera calibration and spacecraft pointing for KIC 9177629."""

from k1848pixels import (
    gzip,
    fits,
    BytesIO,
    get,
    requests,
    sha256,
    np,
    root,
    load,
    cache,
    source,
    write,
)
from kestfetch import response as calibration
from pathlib import Path


def run():
    channels = {}
    with requests.Session() as session:
        for r in source("k1848files.csv"):
            dest = cache / ("point" + r["q"] + ".npz")
            if not dest.exists():
                b = get(session, root + r["name"])
                assert sha256(b).hexdigest() == r["sha"]
                m = load(r)
                with fits.open(BytesIO(gzip.decompress(b)), memmap=False) as f:
                    h = f[0].header
                    key = "%02d.%d" % (h["MODULE"], h["OUTPUT"])
                    x = f[2].header
                    J = np.diag([x["CDELT1"] * 3600, x["CDELT2"] * 3600]) @ np.array(
                        [[x["PC1_1"], x["PC1_2"]], [x["PC2_1"], x["PC2_2"]]]
                    )
                    det = np.array(
                        [x["CRVAL1P"] + x["CRPIX1"] - 1, x["CRVAL2P"] + x["CRPIX2"] - 1]
                    )
                    a = f[1].data
                    t = a["TIME"].astype(float)
                    v = a["FLUX"][:, (f[2].data & 1) > 0].astype(float)
                    good = np.isfinite(t) & np.isfinite(v).all(1) & (a["QUALITY"] == 0)
                    np.testing.assert_equal(t[good], m["t"])
                    pos = np.c_[a["POS_CORR1"][good], a["POS_CORR2"][good]].astype(
                        float
                    )
                    np.savez_compressed(dest, J=J, det=det, pos=pos, key=key)
            with np.load(dest) as m:
                key = str(m["key"])
            if key not in channels:
                channels[key] = calibration(session, key)
                write("k1848cal.csv", list(channels.values()))
            print(r["q"], key, flush=True)


def neighbors():
    file = Path("k1848gaia.csv")
    if not file.exists():
        q = "select source_id,ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec,parallax,ruwe,non_single_star,phot_variable_flag from gaiadr3.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',299.38159,45.592239,0.009)) order by phot_g_mean_mag"
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(query=q, request="doQuery", format="csv", lang="ADQL"),
            timeout=100,
        )
        r.raise_for_status()
        assert r.text.startswith("source_id")
        file.write_bytes(r.content)
    print(len(source("k1848gaia.csv")), "neighbors")


if __name__ == "__main__":
    import sys

    if "--gaia" in sys.argv:
        neighbors()
    else:
        run()
