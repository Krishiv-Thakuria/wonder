"""Two sectors of geometrical coverage outside the TOI-1438 search sample."""

from gj_near import get
from hipqlp import check, np, fits
from rv1438 import P, E
import requests

for s in [22, 52]:
    try:
        name = get(229650439, s)
    except requests.HTTPError as ex:
        print(s, ex.response.status_code, flush=True)
        continue
    a = fits.getdata(name, 1)
    t = a["TIME"]
    for col in [
        "KSPSAP_FLUX" if "KSPSAP_FLUX" in a.columns.names else "DET_FLUX",
        "SAP_FLUX",
    ]:
        y = a[col].astype(float)
        ok = (a["QUALITY"] == 0) & np.isfinite(t + y)
        for p, e in [(5.1396666, 3641.839847), (9.4280902, 3632.101735)]:
            ok &= abs((t - e + p / 2) % p - p / 2) > 0.10
        if sum(ok) < 50:
            continue
        q = check(t[ok], 1e6 * (y[ok] / np.median(y[ok]) - 1), P, E, 0.07)
        print(s, col, len(q), q.round(1), flush=True)
