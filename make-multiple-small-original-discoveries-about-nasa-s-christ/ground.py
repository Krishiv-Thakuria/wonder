"""Coverage audit using public Sky Patrol V3 subtracted+reference fluxes.

The live preliminary part of a download can be replaced by newer reductions.
Published visit statistics capture the search as run, including missing coverage.
"""
import json
import numpy as np
import pandas as pd
from blink import write_csv, WINDOWS
from common import POSITIONS, get

ROOT = "https://asassn-v3.ifa.hawaii.edu/v3"


def sky_patrol(n, pos):
    ra, dec = pos
    meta = get(f"ac{n}", ROOT+f"/stars/cone?dec={dec}&r=6&ra={ra}", b"{", pause=4)
    catalog = json.loads(meta.read_text())
    match = catalog["rows"][0]
    assert match["sep_arcsec"] < 1.0
    sid = match["star_id"]
    url = ROOT+f"/stars/{sid}/lc?format=csv&product=sub_ref"
    path = get(f"live{n}sub.csv", url, b"#", pause=4)
    df = pd.read_csv(path, comment="#")
    df["t"] = df.bjd-2457000.
    # Quoted epoch errors exclude a reference term shared within one reference image.
    df = df[(df.native_quality == 0) & (df.good_image == 1) & (df.band == "g") &
            (df.flux_err_mjy > 0) & (df.flux_err_mjy < .14)].copy()
    return df.sort_values("t")


def visits(df):
    # Simultaneous triplets are a visit, not three nights.
    out = []
    for (camera, ref), g in df.groupby(["camera", "reference_id"]):
        for _, q in g.groupby((g.t.diff() > .03).cumsum()):
            if len(q) < 2:
                continue
            w = 1/q.flux_err_mjy**2
            out.append(dict(sid=q.source_id.iloc[0], camera=camera, ref=ref, t=q.t.mean(),
                            flux=np.average(q.flux_mjy, weights=w), err=1/np.sqrt(w.sum()),
                            exposures=len(q), first_image=q.image.iloc[0]))
    return pd.DataFrame(out).sort_values("t").reset_index(drop=True)


def audit(n, pos):
    df = sky_patrol(n, pos)
    v = visits(df[df.t.between(4250,4400)])
    eligible = v[~v.t.between(4377.92,4390.352)]
    rows = []
    for s in v[v.t.between(4377.92,4390.352)].itertuples():
        baseline = eligible[(eligible.camera == s.camera) & (eligible.ref == s.ref)]
        baseline_med = baseline.flux.median()
        rows.append(dict(Mon=n, ASAS_ID=s.sid, btjd=s.t, camera=s.camera,
                         first_image=s.first_image, exposures=s.exposures,
                         mjy=s.flux, err_mjy=s.err, n_baseline=len(baseline),
                         baseline_mjy=baseline_med, diff_mjy=s.flux-baseline_med))
    for label, sec, c, _, _, h in WINDOWS[n]:
        if sec == 111:
            print(n, label, "exposures inside central window", (abs(df.t-c)<h).sum())
    return rows


if __name__ == "__main__":
    rows = [r for n, pos in POSITIONS.items() for r in audit(n, pos)]
    print(write_csv(rows,"ground").round(4).to_string(index=False))
