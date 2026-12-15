from pathlib import Path
import time, requests

q = """select source_id, ra, dec, phot_g_mean_mag, phot_rp_mean_mag, ruwe
from gaiadr4.gaia_source
where ruwe < 1.4 and (
 (phot_g_mean_mag between 10.3 and 11.8
 and 1=contains(point('ICRS',ra,dec),circle('ICRS',293.323514,76.921710,1.2)))
 or (phot_g_mean_mag between 18.37 and 19.37
 and 1=contains(point('ICRS',ra,dec),circle('ICRS',293.323514,76.921710,0.105)))
 or (phot_g_mean_mag between 19.98 and 20.98
 and 1=contains(point('ICRS',ra,dec),circle('ICRS',280.923735,74.937862,0.105))))"""
r = requests.post(
    "https://gea.esac.esa.int/tap-server/tap/async",
    data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q, PHASE="RUN"),
    allow_redirects=False,
    timeout=90,
)
print(r.status_code)
url = r.headers["Location"]
assert url.startswith("https://gea.esac.esa.int/")
for _ in range(36):
    time.sleep(20)
    p = requests.get(url + "/phase", timeout=90).text
    print(p[:17])
    if "COMPLETED" in p:
        r = requests.get(url + "/results/result", timeout=90)
        print(r.status_code, len(r.content), r.text[:126])
        if r.ok and "source_id" in r.text[:100]:
            Path("dr4field.csv").write_bytes(r.content)
        break
    elif "ERROR" in p or "ABORTED" in p:
        break
