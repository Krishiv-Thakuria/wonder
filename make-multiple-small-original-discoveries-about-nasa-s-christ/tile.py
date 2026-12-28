"""Fetch one IRSA ZTF DR24 HATS partition and retain member light curves.

Reads the file in batches to keep peak memory modest. No private archive login needed.
"""
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import cKDTree
from common import DATA, get, members

URL = "https://ipac-irsa-ztf.s3.amazonaws.com/ztf/enhanced/dr24/lc/hats/ztf_dr24_lc-hats/dataset/Norder=5/Dir=0/Npix=5909/part0.snappy.parquet"
TILE = DATA / "tile.parquet"
NEAR = DATA / "matches.parquet"


def xyz(ra,dec):
    a,d = np.deg2rad(np.array(ra)), np.deg2rad(np.array(dec))
    return np.column_stack((np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)))


def match():
    if NEAR.exists():
        return NEAR
    catalog = members()
    kdt = cKDTree(xyz(catalog.ra,catalog.dec))
    p = pq.ParquetFile(get(TILE.name,URL,b"PAR1"))
    assert p.metadata.num_rows == 669304
    chunks = []
    for batch in p.iter_batches(batch_size=8192):
        t = pa.Table.from_batches([batch])
        sep, idx = kdt.query(xyz(t["objra"],t["objdec"]))
        sep = np.rad2deg(2*np.arcsin(sep/2))*3600
        k = sep < 2
        if not k.any():
            continue
        out = t.filter(pa.array(k)).flatten().append_column(
            "seq",pa.array(catalog.index.values[idx[k]])).append_column("sep",pa.array(sep[k]))
        chunks.append(out.rename_columns([s.split(".")[-1] for s in out.column_names]))
    q = pa.concat_tables(chunks)
    pq.write_table(q,NEAR)
    return NEAR


def records():
    df = pq.ParquetFile(match()).read().to_pandas()
    return df.sort_values(["seq","filterid","objectid"]).reset_index(drop=True)


if __name__ == "__main__":
    df = records()
    print(len(df),"possible object matches across",df.seq.nunique(),"member candidates")
    print(df.groupby(["filterid","fieldid"]).nepochs.describe().round(1))
    print(df[df.sep<.8].groupby("filterid").seq.nunique())
