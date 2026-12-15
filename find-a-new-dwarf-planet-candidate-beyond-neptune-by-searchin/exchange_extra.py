"""Audit dates outside a joint Rubin and DECam fit using unfiltered cones."""
import numpy as np,pandas as pd,json,gzip,argparse
from exchange_id import input_data,Fit,AS,norm,vec
from fink_archive import path,cones
from sky_bridge import southern_fields,detections,metadata
from crowded_confirmation import filters
import galactic_follow as follow


def audit(i,trial,remote):
    w,x,f=input_data(i,trial)
    for r in x.itertuples():
        if r.station!='W84':continue
        for tag,c,p in southern_fields():
            if AS*norm(vec(*c[:2])-vec(r.ra,r.dec))>3600*c[2]:continue
            a=detections(p)
            q=a[a.id==r.id]
            if len(q):print(tag,q.round(6).to_string(index=False),flush=True)
    path0=path(*cones()[i],radius=1800 if i==1 else 4320)
    q=pd.DataFrame(json.loads(gzip.decompress(path0.read_bytes())))
    t=q['r:midpointMjdTai'].values-37/86400
    ts,ix=np.unique(t,return_inverse=True)
    rd,cov,_=f.predict(ts,'X05')
    q['mjd']=t
    q['sep']=AS*norm(vec(q['r:ra'],q['r:dec'])-vec(*rd[ix].T))
    q['sigma']=np.sqrt(np.linalg.eigvalsh(cov[ix])[:,1])
    print('Rubin',len(q),'alerts',len(ts),'exposures',len(np.unique(ts.astype(int))),'nights')
    print(q.nsmallest(7,'sep').round(6).to_string(index=False),flush=True)
    q.nsmallest(15,'sep').to_csv(w/'rubin.csv',index=False)
    a=metadata().copy()
    a=a[AS*norm(vec(a.ra,a.dec)-vec(x.ra.mean(),x.dec.mean()))<13*3600].copy()
    a['mid']=a.mjd+a.exptime/172800.
    a=a[np.min(abs(a.mid.values[:,None]-x.mjd.values),axis=1)>.55].copy()
    rd,cov,_=f.predict(a.mid.values,'W84')
    a['ra0'],a['dec0']=rd.T
    a['sep']=AS*norm(vec(a.ra,a.dec)-vec(*rd.T))/3600
    a['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    a['margin']=a.depth95+a['filter'].map(filters)-x.V.median()
    a=a[a.sep<1.12].copy().reset_index(drop=True)
    a.to_csv(w/'plane70-predictions.csv',index=False)
    print('independent DECam exposures',len(a),'dates',a.mid.astype(int).nunique(),'precise',sum(a.sigma<1.5),flush=True)
    print(a[['mid','ra0','dec0','sep','sigma','margin','filter']].round(4).head(14).to_string(index=False))
    if len(a) and remote:
        follow.folder=w
        follow.survey(x,f)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tile',type=int)
    p.add_argument('trial',type=int)
    p.add_argument('--remote',action='store_true')
    a=p.parse_args()
    audit(a.tile,a.trial,a.remote)
