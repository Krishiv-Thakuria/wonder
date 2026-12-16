"""Predict more DECam visits of a three-night VR sequence from March 2016."""
from decam_angulargraph import *
from decam_colorextra import query
from canfind_span import predict,statecols
from sky import observer,tdb
from survey_api import nsc,write
from itertools import combinations
w=work/'1111'/'track1'
def short(w=w):
    x=pd.read_csv(w/'motion.csv')
    s=pd.read_csv(w/'family.csv')
    y=pd.read_csv(w/'plan.csv')
    ex=all_visits()
    meta=ex[(ex.mjd>57474)&(ex.mjd<57483)].copy()
    meta=meta[AS*norm(vec(meta.ra,meta.dec)-vec(x.ra.mean(),x.dec.mean()))<4250].copy()
    meta['mid']=meta.mjd+meta.exptime/172800.
    meta=meta[~meta.expnum.isin(x.expnum)]
    u=predict(s[statecols].to_numpy(),tdb(meta.mid.to_numpy())-s.epoch.iloc[0],observer(meta.mid,'W84'))[0]
    mid=unit(u.mean(axis=0))
    meta['pra'],meta['pdec']=lonlat(mid)
    meta['sig']=AS*norm(u-mid).max(axis=0)+.5
    meta.to_csv(w/'extra-visits.csv',index=False)
    print(len(meta),'unused exposures',flush=True)
    f=w/'extra.csv.gz'
    if not f.exists():
        if (ROOT/'halt').exists():return
        raw=nsc(query(meta),timeout=225)
        if not raw.startswith(b'mjd,ra,dec') or raw.count(b'\n')>=3000:raise ValueError(raw[:140])
        write(f,raw)
    z=pd.read_csv(f)
    if not len(z):return
    b=timed(z,ex)
    p=meta.set_index('expnum').loc[b.expnum]
    b['sep']=AS*norm(vec(b.ra,b.dec)-vec(p.pra,p.pdec))
    print('catalog',len(b),flush=True)
    print(b.nsmallest(12,'sep')[['mjd','expnum','objectid','V','flags','sep']].round(4).to_string(index=False),flush=True)
    t=b[(b.sep<1.2)&(abs(b.V-x.V.median())<1.3)].sort_values('sep').drop_duplicates('expnum')
    z=pd.concat([x,t],ignore_index=True).sort_values('mjd')
    if not len(t):return
    y=profile(z,nr=1200,nv=41)
    if len(y):
        d=y[y.delta<9]
        print('updated',len(z),'nights',(z.mjd-.6).astype(int).nunique(),'range',d[['r','H','chi','rms']].agg(['min','max']).round(4).to_string())
        z.to_csv(w/'updated.csv',index=False)
        d.to_csv(w/'refit.csv.gz',index=False)
if __name__=='__main__':short()
