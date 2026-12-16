"""Collect the Gaia DR3 field and Kepler response calibrations for KIC 6587002."""

from kestfetch import Path, requests, fits, write, response, photos


def run():
    files = photos("6587002")
    assert len(files) == 13
    detectors = set()
    for f in files:
        h = fits.getheader(f, 0)
        detectors.add("%02d.%d" % (h["MODULE"], h["OUTPUT"]))
    q = (
        "select source_id,ra,dec,phot_g_mean_mag,bp_rp,pmra,pmdec,parallax,ruwe,non_single_star,phot_variable_flag from gaiadr3.gaia_source where "
        f"1=contains(point('ICRS',ra,dec),circle('ICRS',{h['RA_OBJ']},{h['DEC_OBJ']},0.009))"
    )
    f = Path("k196gaia.csv")
    if not f.is_file():
        try:
            r = requests.get(
                "https://gea.esac.esa.int/tap-server/tap/sync",
                params=dict(query=q, request="doQuery", format="csv", lang="ADQL"),
                timeout=120,
            )
            r.raise_for_status()
            assert r.text.startswith("source_id")
            f.write_bytes(r.content)
        except Exception as error:
            print("retry Gaia", str(error)[:144], flush=True)
    with requests.Session() as s:
        rows = [response(s, key) for key in sorted(detectors)]
    write("k196prf.csv", rows)


if __name__ == "__main__":
    run()
