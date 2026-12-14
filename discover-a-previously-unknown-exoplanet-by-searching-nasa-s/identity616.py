import requests

services = [
    (
        "gaia616.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        "SELECT source_id,ra,dec,phot_g_mean_mag,parallax,pmra,pmdec,ruwe,non_single_star,radial_velocity,radial_velocity_error FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',15.305480327,-45.299131,0.04))",
    ),
]
for path, url, q in services:
    try:
        r = requests.get(
            url,
            params=dict(request="doQuery", lang="ADQL", format="csv", query=q),
            timeout=75,
        )
        r.raise_for_status()
        print(path, r.text[:450], flush=True)
        if "ra,dec" in r.text[:120].lower():
            open(path, "wb").write(r.content)
    except Exception as ex:
        print(str(ex)[:120])
