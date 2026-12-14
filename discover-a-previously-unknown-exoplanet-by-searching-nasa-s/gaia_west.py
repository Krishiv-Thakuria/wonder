import requests

q = """SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,phot_variable_flag
FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',220.545144,-57.805893,0.018))"""
for host in [
    "https://gea.esac.esa.int/tap-server/tap/sync",
    "https://gaia.aip.de/tap/sync",
]:
    try:
        r = requests.get(
            host,
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            timeout=80,
        )
        print(r.status_code, r.text[:100], flush=True)
        if "source_id," in r.text[:120].lower():
            open("field.csv", "wb").write(r.content)
            break
    except Exception as ex:
        print(str(ex)[:120])
