"""Retrieve public CARMENES DR1 velocities with simultaneous activity diagnostics."""

import requests
from pathlib import Path


def fetch():
    fields = "object,bjd,rv,err_rv,a_rv,err_a_rv,dlw,ccf_rv,ccf_fwhm,ccf_bis,halpha,cai,nad1,nad2,spec_flag,berv"
    params = dict(
        REQUEST="doQuery",
        LANG="ADQL",
        FORMAT="csv",
        MAXREC=100000,
        QUERY=f"SELECT {fields} FROM carmenes.rvs ORDER BY object,bjd",
    )
    r = requests.get(
        "https://dc.zah.uni-heidelberg.de/tap/sync", params=params, timeout=180
    )
    r.raise_for_status()
    assert r.text.startswith(fields) and 10000 < len(r.text.splitlines()) < 100000, (
        r.text[:250]
    )
    Path("carmenes.csv").write_bytes(r.content)
    print(len(r.text.splitlines()) - 1)


if __name__ == "__main__":
    fetch()
