"""Bulk selection of unassociated bright singletons from ALeRCE via TAP."""
import time,argparse,gzip
from io import BytesIO
from pathlib import Path
import numpy as np,pandas as pd
from ztf_catalog import root,query,path,cols
from ztf_sweep import fields
from ztf_tracks import site


def sql(ra,dec,r):
    return ("SELECT "+cols+",s.ssdistnr,s.ssnamenr FROM ztf.object AS o "+
            "JOIN ztf.detection AS d ON d.oid=o.oid LEFT OUTER JOIN ztf.ss_ztf AS s ON s.oid=o.oid "+
            "WHERE o.ndet=1 AND d.isdiffpos=1 AND d.magpsf BETWEEN 16.0 AND 21.5 "+
            "AND d.sigmapsf BETWEEN 0.005 AND 0.3 AND (d.rb>0.4 OR d.drb>0.6) "+
            "AND (s.ssdistnr IS NULL OR s.ssdistnr<0 OR s.ssdistnr>2.0) AND "+
            f"1=CONTAINS(POINT('ICRS',o.meanra,o.meandec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{r:.7f}))")


def fetch(ra,dec,r):
    s=sql(ra,dec,r)
    p=path(s)
    root.mkdir(exist_ok=True,parents=True)
    if not p.exists():
        t=time.monotonic()
        raw=query(s,125000)
        if not raw.startswith(b'candid,oid,mjd,ra,dec'):raise ValueError(raw[:260])
        n=raw.count(b'\n')-1
        if n in {1000,2000,5000,10000,20000,50000,100000}:raise ValueError('possible truncation')
        tmp=p.with_suffix('.tmp')
        tmp.write_bytes(gzip.compress(raw,compresslevel=3))
        tmp.replace(p)
        print(p.name,'positions',n,'seconds',round(time.monotonic()-t,2),flush=True)
    return pd.read_csv(p)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--tile',type=int,default=6)
    p.add_argument('--radius',type=float,default=None)
    a=p.parse_args()
    ra,dec,r=fields()[a.tile]
    x=fetch(ra,dec,a.radius or r)
    print(x.head(3).round(4).to_string(index=False))
    print('unique',x.oid.nunique(),x.candid.nunique())
