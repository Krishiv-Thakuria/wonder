"""Nightly and season-level summaries for clean DR24 g and r light curves.

Field 513 in HEALPix NESTED order 5 pixel 5909 only. Same object ID per band.
"""
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from astropy.time import Time
from common import DATA, OUT, members
from tile import TILE, records

EDGES = Time([f"{i}-07-01" for i in range(2018,2026)]).mjd
YEARS = np.arange(2018,2025)
FIELD = DATA / "field.parquet"


def nightly(batch):
    """Process a batch with Pandas groupby instead of looping over nights."""
    keep = (batch["fieldid"] == 513) & batch.filterid.isin([1,2]) & (batch.nepochs >= 60)
    rec = batch[keep].reset_index(drop=True)
    if rec.empty:
        return pd.DataFrame()
    t = np.concatenate(rec.hmjd.to_numpy())
    v = np.concatenate(rec.mag.to_numpy()).astype(float)
    e = np.concatenate(rec.magerr.to_numpy())
    flags = np.concatenate(rec.catflags.to_numpy())
    good = ((flags == 0) & (e > 0) & (e < .10) & (v >= 13.4) & (v < 20.5) &
            (t >= EDGES[0]) & (t < EDGES[-1]))
    idx = np.repeat(rec.index.to_numpy(),rec.nepochs.to_numpy())[good]
    h = pd.DataFrame({"k": idx, "night": np.floor(t[good]).astype(int), "t": t[good], "mag": v[good],
                      "err": e[good]}).groupby(["k","night"],sort=False).median().reset_index()
    keep_cols = ["objectid","filterid","rcid","objra","objdec"]
    if "seq" in rec:
        keep_cols.extend(["seq","sep"])
    h["year"] = 2018+np.searchsorted(EDGES,h.t,side="right")-1
    return h.join(rec[keep_cols],on="k").drop(columns="k")


def summarize(h):
    if h.empty:
        return pd.DataFrame()
    g = h.groupby(["objectid","year"],sort=False)
    a = g.agg(med=("mag","median"),n=("mag","size"),t0=("t","min"),t1=("t","max"),
              en=("err","median"),band=("filterid","first"),rc=("rcid","first"),
              ra=("objra","first"),dec=("objdec","first")).reset_index()
    return a[(a.n >= 12) & ((a.t1-a.t0) >= 60)]


def field():
    """Season medians for comparison objects from the same tile, cuts and channel."""
    if not FIELD.exists():
        pieces = []
        for i,batch in enumerate(pq.ParquetFile(TILE).iter_batches(batch_size=4096)):
            if i%20==0:
                print("tile batch",i,flush=True)
            b = pa.Table.from_batches([batch]).flatten().to_pandas()
            b.columns = [col.split(".")[-1] for col in b.columns]
            pieces.append(summarize(nightly(b)))
        a = pd.concat(pieces,ignore_index=True)
        a.to_parquet(FIELD,index=False)
    return pd.read_parquet(FIELD)


def sample():
    rec = records()
    rec = rec[(rec.sep < .8) & (rec.fieldid == 513) & (rec.filterid <= 2)]
    # Maximize number of recorded epochs in the case of multiple nearest detections.
    rec = rec.sort_values(["nepochs","objectid"]).drop_duplicates(["seq","filterid"],keep="last")
    h = nightly(rec)
    a = summarize(h).merge(rec[["objectid","seq","sep"]],on="objectid",validate="many_to_one")
    return h, a


def score(seq, red, green):
    best = None
    for y in range(2020,2024):
        # Two consecutive seasons on either side of the boundary.
        years = np.arange(y-2,y+2)
        r = red.reindex(years).to_numpy()
        g = green.reindex(years).to_numpy()
        if not np.isfinite(np.r_[r,g]).all():
            continue
        dr, dg = r[2:].mean()-r[:2].mean(), g[2:].mean()-g[:2].mean()
        sign = 1 if dr>0 else -1
        gap = lambda arr: (sign*arr[2:]).min()-(sign*arr[:2]).max()
        if best is None or gap(r)>best["gap_r"]:
            best = dict(seq=seq,start=y,dm_r=dr,dm_g=dg,gap_r=gap(r),gap_g=gap(g))
    return best


def rank(a):
    values = a.pivot(index="seq",columns=["band","year"],values="med")
    rows = [score(seq,v[2],v[1]) for seq,v in values.iterrows()]
    return pd.DataFrame([r for r in rows if r is not None]).sort_values("gap_r",ascending=False)


if __name__ == "__main__":
    h,a = sample()
    stats = rank(a).join(members()[["Mon","2MASS","Gaia"]],on="seq")
    print(len(stats),"eligible of",len(members()))
    print(stats.head(15).round(3).to_string(index=False))
    stats.to_csv(OUT/"ranking.csv",index=False,float_format="%.6f")
    ref = field()
    print(ref.objectid.nunique(),"field IDs", len(ref),"valid object seasons")
