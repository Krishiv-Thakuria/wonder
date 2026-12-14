"""Optional lightweight route using the mean positions of single-detection objects."""
from ztf_catalog import root,query,path
import time,pandas as pd,io,gzip,argparse


def objects(ra,dec,r):
    return f"SELECT oid,firstmjd,meanra,meandec,ndet,diffpos,stellar FROM ztf.object WHERE ndet=1 AND 1=CONTAINS(POINT('ICRS',meanra,meandec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{r:.7f}))"


def get(sql):
    root.mkdir(exist_ok=True,parents=True)
    dst=path(sql)
    if not dst.exists():
        raw=query(sql)
        t=pd.read_csv(io.BytesIO(raw))
        if not set(['oid','firstmjd','meanra','meandec']).issubset(t):raise ValueError(raw[:200])
        if len(t) in [1000,2000,5000,10000,20000,50000,100000]:raise ValueError('check truncation')
        tmp=dst.with_suffix('.tmp')
        tmp.write_bytes(gzip.compress(raw,compresslevel=3))
        tmp.replace(dst)
    return pd.read_csv(dst)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ra',type=float)
    p.add_argument('dec',type=float)
    p.add_argument('radius',type=float)
    a=p.parse_args()
    t=time.monotonic()
    sql=objects(a.ra,a.dec,a.radius)
    w=get(sql)
    print(path(sql).name,'raw',len(w),'times',w.firstmjd.nunique(),'dates',w.firstmjd.astype(int).nunique(),'seconds',round(time.monotonic()-t,2))
    print(w.head(4))
    print(w.diffpos.value_counts().head(8))
