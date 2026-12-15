"""Collect short-lived LSST DIA objects and underlying alerts from ALeRCE."""
from ztf_catalog import query,requests,pd,time,hashlib,BytesIO
from survey_api import ROOT,write
import numpy as np,argparse

base=ROOT/'rubin'


def fetch(sql,limit=130000):
    sql=' '.join(sql.split())
    w=base/(hashlib.sha256(sql.encode()).hexdigest()[:20]+'.csv.gz')
    if not w.exists():
        t=time.monotonic()
        raw=query(sql,limit)
        print('received',raw.count(b'\n')-1,'rows',len(raw),'bytes in',round(time.monotonic()-t,1),flush=True)
        write(w,raw)
    return pd.read_csv(w,low_memory=False)


def region(ra,dec,r,minimum=2,maximum=5):
    return f"""SELECT o.oid,o.meanra,o.meandec,o.firstmjd,o.lastmjd,o.n_det FROM alerce_tap.object AS o
    WHERE o.sid=1 AND o.n_det BETWEEN {minimum} AND {maximum} AND o.deltamjd<0.4
    AND 1=CONTAINS(POINT('ICRS',o.meanra,o.meandec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{r:.7f}))"""


def details(ids):
    q=','.join(str(int(v)) for v in ids)
    assert 1<=len(ids)<=200
    return f"""SELECT d.oid,d.measurement_id,d.ra,d.dec,d.band,d.mjd,l.visit,l.detector,l.psfflux,
        l.psffluxerr,l.isnegative,l.diaobjectid,l.ssobjectid,l.raerr,l.decerr
        FROM alerce_tap.detection AS d JOIN alerce_tap.lsst_detection AS l
        ON d.oid=l.oid AND d.measurement_id=l.measurement_id AND d.sid=l.sid
        WHERE d.sid=1 AND d.oid IN ({q})"""


def probe(ra,dec,r):
    d=fetch(region(ra,dec,r,1))
    print('source count',len(d),'nights',d.firstmjd.astype(int).nunique(),d.n_det.value_counts().to_dict(),flush=True)
    print(d.head(3).to_string(index=False),flush=True)
    if len(d):
        time.sleep(20)
        b=fetch(details(pd.concat([d.head(5),d[d.n_det>1].head(10)]).oid.unique()))
        print(b.head(7).to_string(index=False),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('ra',type=float,nargs='?',default=248.9)
    p.add_argument('dec',type=float,nargs='?',default=-14.63)
    p.add_argument('r',type=float,nargs='?',default=.35)
    a=p.parse_args()
    probe(a.ra,a.dec,a.r)


def joined(ra,dec,r):
    f=details([1]).split('WHERE')[0]
    return f+''' JOIN alerce_tap.object AS o ON d.oid=o.oid AND d.sid=o.sid
    WHERE d.sid=1 AND l.psfflux>0 AND '''+region(ra,dec,r,2,8).split('WHERE')[1]
