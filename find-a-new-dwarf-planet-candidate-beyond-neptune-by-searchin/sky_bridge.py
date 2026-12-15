"""Predict independent DECam visits from two pairs of SkyMapper positions."""
import time,json,argparse
from functools import lru_cache
import numpy as np,pandas as pd
from skyfit import fields,prepare,filtered,file,get,root,site
from skypairs import folder
from survey_download import fields as southern
from survey_match import prepare as catalog
from survey_api import ROOT
from survey_fields import exposures
from galactic_fields import fields as galactic,base
from ztf_extra import build,match,cols,keys
from ztf_sparse import seasons
from sky import vec,norm,AS,elements
from orbit import Fit
from known import Catalog

where=root/'bridge'


def southern_fields():
    for i,f in southern():
        p=ROOT/'fields'/f'{i:04d}.csv.gz'
        if p.exists():yield 's'+str(i),f,p
    for r in galactic().itertuples():
        p=base/f'{r.tile:03d}.csv.gz'
        if p.exists():yield 'g'+str(r.tile),(r.ra,r.dec,r.radius),p


@lru_cache(maxsize=5)
def detections(p):
    e=metadata()
    a=catalog(pd.read_csv(p),e,wide=True)
    return a[['mjd','ra','dec','expnum','filter','mag','err','V','flags','id']].dropna().reset_index(drop=True)


@lru_cache(None)
def metadata():
    return exposures().sort_values('mjd').reset_index(drop=True)


def solve(r,x,target):
    d=pd.concat([x[['ra','dec','mjd','V']].assign(code=site),
                 target[['ra','dec','mjd','V']].assign(code='W84')],ignore_index=True)
    t=d.mjd.values
    def one(u,st):
        return Fit(u.mjd.values,u.code.values.astype('S3'),u.ra.values,u.dec.values,.2,
                   epoch=r.epoch,limits=(t.min()-1,t.max()+1)).solve(st)
    st=r[cols].to_numpy(dtype=float)
    f=one(d,st)
    e=elements(f.state)
    nseason=len(np.unique(seasons(t,x.ra.iloc[0])))
    result=dict(arc=np.ptp(t),seasons=nseason,rms=f.rms,dV=np.ptp(d.V),
                H=np.median(d.V-5*np.log10(e['r']*norm(f.state[:3]-f.obs))),**e)
    if e['a']<=0 or e['q']<8 or f.rms>.35:return result
    misses=[]
    for j in range(len(d)):
        g=one(d.drop(index=j),f.state)
        rd,c,_=g.predict(t[j:j+1],d.code.iloc[j])
        err=AS*norm(vec(*rd[0])-vec(d.ra.iloc[j],d.dec.iloc[j]))
        misses.append(err)
    return dict(**result,hold=max(misses),outside=misses[-1],epoch=f.epoch,**dict(zip(cols,f.state)))


def compare(f,a,d,i,tag,field,p,w):
    q=detections(p)
    w.mkdir(exist_ok=True,parents=True)
    h,n=match(f,q,a,field,w,window=2400.,station='W84',seeds=d)
    stats=dict(tile=i,survey=tag,orbits=len(a),targets=len(q),visits=q.mjd.nunique(),
               all=int(n[0]),inside=int(n[1]),hits=[0]*9,fits=0)
    rows=[]
    if len(h):
        mag=d.V.to_numpy()[a[keys].values[h.trial]]
        y=h[(h.sep<2.5)&(abs(q.V.to_numpy()[h.member]-np.median(mag,axis=1))<=1.35)]
        stats['hits']=y.groupby('control').size().reindex(range(9),fill_value=0).to_list()
        for s in y[y.control==0].itertuples():
            r=a.iloc[s.trial]
            x=d.iloc[r[keys].values.astype(int)]
            t=q.iloc[[s.member]]
            assert t.id.iloc[0]==s.id
            try:result=solve(r,x,t)
            except (ValueError,OverflowError,np.linalg.LinAlgError) as err:result=dict(error=str(err)[:90])
            rows.append(dict(trial=s.trial,ids=r.ids,extra=s.id,sep=s.sep,**result))
        if rows:
            m=pd.DataFrame(rows)
            stats['fits']=len(m)
            m.to_csv(w/'trials.csv',index=False)
            q[q.id.isin(m.extra)].to_csv(w/'decam.csv',index=False)
            d[d.id.isin(' '.join(m.ids).split())].to_csv(w/'sky.csv',index=False)
            print('trial',i,tag,m.round(4).to_string(index=False)[:550],flush=True)
        if len(y):y.to_csv(w/'hits.csv',index=False)
    t=w/'stats.tmp'
    t.write_text(json.dumps(stats,default=lambda x:x.item()))
    t.replace(w/'stats.json')
    print('done',i,tag,n.tolist(),stats['hits'],flush=True)


def run(minutes):
    f=build(where)
    end=time.monotonic()+minutes*60
    table=fields()
    while True:
        candidates=list(southern_fields())
        for r in table.itertuples():
            if (ROOT/'halt').exists() or (root/'stop').exists():return
            b=folder/f'{r.tile:03d}'
            if not (b/'stats.json').exists() or not (b/'orbits.csv.gz').exists():continue
            a=None
            for tag,field,p in candidates:
                w=where/f'{r.tile:03d}-{tag}'
                if (w/'stats.json').exists() or AS*norm(vec(r.ra,r.dec)-vec(*field[:2]))>8*3600:continue
                if a is None:
                    a=pd.read_csv(b/'orbits.csv.gz')
                    d=prepare(get(filtered(r),200000))
                    assert all(' '.join(x)==y for x,y in zip(d.id.to_numpy()[a[keys].values],a.ids))
                compare(f,a,d,r.tile,tag,field,p,w)
        if time.monotonic()>end:return
        time.sleep(75)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0)
    run(p.parse_args().minutes)
