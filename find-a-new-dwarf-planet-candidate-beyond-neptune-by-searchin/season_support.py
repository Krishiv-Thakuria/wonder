"""Measure predictive failures and look for a sixth night in original NSC rows."""
import time,argparse,json
import numpy as np
import pandas as pd
from sky import norm,vec,basis,AS,tdb,observer,elements
from orbit import Fit
from season_fifth import ROOT,outdir,pool
from survey_fields import exposures
from survey_download import fields
from survey_expected import exact
from known import Catalog


def gaps(tag,d,st,epoch):
    results=[]
    x=d.sort_values('mjd').reset_index(drop=True)
    sessions=(np.diff(x.mjd.values,prepend=x.mjd.iloc[0])>140).cumsum()
    # Test exclusion of every position separately, and label full single-night
    # seasons, which have no other point in the same observing window.
    for k in range(len(x)):
        train=x[x.index!=k]
        test=x.iloc[k]
        rec=dict(tag=tag,removed=test.id,alone=np.sum(sessions==sessions[k])==1)
        try:
            f=Fit(train.mjd.values,'W84',train.ra.values,train.dec.values,.2,
                  epoch=epoch,limits=(x.mjd.min(),x.mjd.max()))
            f.solve(st)
            a,c,_=f.predict(np.array([test.mjd]),'W84')
            miss=AS*norm(vec(*a[0])-vec(test.ra,test.dec))
            rec.update(bound=elements(f.state)['e']<1.,miss=miss,
                       pred_sigma=np.sqrt(max(np.linalg.eigvalsh(c[0]))),train_rms=f.rms)
        except Exception as exc:rec['error']=type(exc).__name__
        results.append(rec)
    return pd.DataFrame(results)


def projected(tag,d,state,exp,raw,tile,field):
    data=np.load(state)
    epoch=float(data['epoch'])
    st=data['state']
    obs=d.mjd.to_numpy()
    outside=abs(exp.mjd.values[:,None]-obs[None,:]).min(axis=1)>.5
    e=exp[outside].reset_index(drop=True)
    t=e.mjd.values+e.exptime.values/172800
    t0=min(np.min(t),min(obs))
    t1=max(np.max(t),max(obs))
    f=Fit(obs,'W84',d.ra.values,d.dec.values,.20,epoch=epoch,limits=(t0,t1))
    f.state=st
    f.cov=data['cov']
    pos,cov,rho=f.predict(t,'W84')
    s=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    u=vec(*pos.T)
    inside=(norm(u-vec(*field[:2]))*AS<field[2]*3600)&(norm(u-vec(e.ra,e.dec))*AS<1.10*3600)
    r=e.loc[inside,['expnum','filter','depth95']].copy()
    r['mid']=t[inside]
    r['sigma']=s[inside]
    r['ra'],r['dec']=pos[inside].T
    r['expected']=d.V.median()-r['filter'].map({'g':-.43,'r':.30,'i':.54,'z':.68,'VR':.1})
    r['margin']=r.depth95-r.expected
    r['cam']=norm(u[inside]-vec(e.ra,e.dec)[inside])*AS/3600
    r['tag']=tag
    # A missing entry is NOT a non-detection. The singleton catalog can omit
    # a source because of merging, detector gaps or invalid photometry.
    m=raw.merge(r[['expnum','mid','ra','dec','sigma']],on='expnum',suffixes=('','_pred'))
    m['sep']=norm(vec(m.ra,m.dec)-vec(m.ra_pred,m.dec_pred))*AS
    m['magerr']=m.V-d.V.median()
    keep=m[(m.sep<3.)&(abs(m.magerr)<1.35)].copy()
    if len(keep):keep.to_csv(outdir/'support'/(tag+'-hits.csv'),index=False)
    r.to_csv(outdir/'support'/(tag+'-pred.csv'),index=False)
    test=gaps(tag,d,st,epoch)
    test.to_csv(outdir/'support'/(tag+'-test.csv'),index=False)
    return dict(tag=tag,fields=len(r),additional=len(keep),close=int(sum(keep.sep<.7)),
        bright=int(sum((r.margin>1.)&(r.sigma<1.)&(r.cam<.90))),
        min_miss=float(test.miss.min()),max_miss=float(test.miss.max()),
        bound=int(test.bound.sum()),singletons=int(test.alone.sum()))


def run(minutes):
    end=time.time()+60*minutes
    dest=outdir/'support'
    dest.mkdir(exist_ok=True)
    exp=exposures().sort_values('mjd').reset_index(drop=True)
    centers=dict(fields())
    failed=set()
    while True:
        last=None
        for path in sorted(outdir.glob('*.npz')):
            tag=path.stem
            tmp=dest/(tag+'.json')
            if tag in failed or tmp.exists() or not path.with_suffix('.csv').exists():continue
            try:
                tile=int(tag[:4])
                if tile!=last:
                    raw=pool(tile,exp)
                    field=centers[tile]
                    e=exp[norm(vec(exp.ra,exp.dec)-vec(*field[:2]))*AS<(field[2]+1.2)*3600]
                    last=tile
                r=projected(tag,pd.read_csv(path.with_suffix('.csv')),path,e,raw,tile,field)
                tmp.write_text(json.dumps(r))
                print(tag,'checks',r['fields'],'additional',r['additional'],'close',r['close'],
                      'max miss',round(r['max_miss'],3),'bound',r['bound'],flush=True)
            except Exception as ex:
                failed.add(tag)
                print('failed',tag,repr(ex)[:240],flush=True)
        if time.time()>end or (ROOT/'halt').exists():break
        time.sleep(45)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--minutes',type=float,default=0.)
    run(p.parse_args().minutes)
