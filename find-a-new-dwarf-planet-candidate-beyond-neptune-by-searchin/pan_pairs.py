"""Pan-STARRS DR2 candidate discovery among objects with only a few measurements."""
import argparse,time,hashlib,requests
import numpy as np,pandas as pd
from pan_single import folder,url,write,cols,Catalog,Fit,vec,AS,norm,state
from survey_api import ROOT

dest=folder/'pairs'
columns=cols+['posMeanChisq','nStackDetections','ng','nr','ni','nz','ny']
colors=np.array([-.43,.32,.55,.70,.76])


def fetch(ra,dec,radius,upper=.09,stack=2,low=2,high=6):
    params=dict(ra=round(ra,7),dec=round(dec,7),radius=radius,pagesize=65000,
                columns='['+','.join(columns)+']')
    params.update({'nDetections.gte':low,'nDetections.lte':high,'raMeanErr.lte':upper,
                   'epochMean.gte':54500,'nStackDetections.lte':stack})
    p=dest/(hashlib.sha256(str(params).encode()).hexdigest()[:18]+'.csv.gz')
    if not p.exists():
        start=time.monotonic()
        with requests.get(url+'mean.csv',params=params,stream=True,timeout=(25,230)) as r:
            r.raise_for_status()
            a=bytearray()
            for part in r.iter_content(131072):
                a.extend(part)
                if len(a)>24_000_000:raise ValueError('dense field')
        if not a.lower().startswith(b'objid,') or not a.endswith(b'\n'):raise ValueError(a[:200])
        if a.count(b'\n')>=65001:raise ValueError('page overflow')
        print('retrieved',ra,dec,radius,a.count(b'\n')-1,'seconds',round(time.monotonic()-start,2),flush=True)
        write(p,a)
    d=pd.read_csv(p)
    assert d.nDetections.between(low,high).all() and d.nStackDetections.le(stack).all() and d.raMeanErr.le(upper+.00001).all()
    return d


def prepare(d):
    f=d.rename(columns={'raMean':'ra','decMean':'dec','epochMean':'mjd'}).copy()
    f['id']='P'+f.objID.astype(str)
    m=f[[x+'MeanPSFMag' for x in 'grizy']].to_numpy()
    e=f[[x+'MeanPSFMagErr' for x in 'grizy']].to_numpy()
    ok=(m>14)&(m<24)&(e>0)&(e<.3)
    j=np.argmin(np.where(ok,e,999.),axis=1)
    f['V']=(m+colors)[np.arange(len(f)),j]
    f['err']=e[np.arange(len(f)),j]
    f['band']=np.array(list('grizy'))[j]
    f['nfilters']=np.sum(f[['ng','nr','ni','nz','ny']].values>0,axis=1)
    f['dt']=0.
    f['dr']=0.
    return f[ok.any(axis=1)&f.mjd.between(54500,58000)].sort_values(['mjd','ra','id']).drop_duplicates('id').reset_index(drop=True)


def truth(x,name='Eris'):
    cat=Catalog()
    j=next(k for k,v in enumerate(cat.name) if v.endswith(' '+name))
    t,ix=np.unique(x.mjd,return_inverse=True)
    a=Fit(t,'F51',t*0,t*0,.17,epoch=cat.t[j])
    v,_,_=a.evaluate(state(cat,j),a.t,a.obs)
    sep=AS*norm(vec(x.ra,x.dec)-v[ix])
    return x[sep<1.5].assign(sep=sep[sep<1.5])


def see(d,name='Eris'):
    x=prepare(d)
    print('retained',len(x),'raw',len(d),'one band',sum(x.nfilters==1))
    print(x.groupby(['nDetections','nStackDetections']).agg(dict(ra='size',V='median',posMeanChisq='median')).round(4).to_string(),flush=True)
    a=truth(x,name)
    print('truth',len(a),'dates',a.mjd.astype(int).nunique(),flush=True)
    print(a[['id','mjd','V','band','err','nDetections','nfilters','nStackDetections','posMeanChisq','sep']].round(5).to_string(index=False),flush=True)


if __name__=='__main__':
    see(fetch(25.1,-3.80,.65))
