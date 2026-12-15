from pathlib import Path
import time, requests

q = "select source_id,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,phot_bp_n_obs,phot_rp_n_obs,parallax,parallax_error from gaiadr4.gaia_source where source_id in (2289861989958240384,2289861985663068160,2268101727131230464,2268101727130482304,5271055170145701248)"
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
            Path("dr4colors.csv").write_bytes(r.content)
        break
    elif "ERROR" in p or "ABORTED" in p:
        break
