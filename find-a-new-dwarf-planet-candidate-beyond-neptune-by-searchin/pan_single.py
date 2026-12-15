"""Direct Pan-STARRS1 DR2 mean catalog positions from one detection."""
import argparse,hashlib,requests,time
import numpy as np,pandas as pd
from survey_api import write,ROOT
from survey_expected import Catalog,Fit,state,vec,norm,AS,lonlat

folder=ROOT/'pan'
url='https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/'
bands='grizy'
cols=['objID','raMean','decMean','raMeanErr','decMeanErr','epochMean','nDetections','qualityFlag','objInfoFlag']
cols+=[x+'MeanPSFMag'+ext for ext in ['', 'Err'] for x in bands]


def fetch(ra,dec,rad,n=1):
    params=dict(ra=round(ra,7),dec=round(dec,7),radius=rad,pagesize=80001,
                columns='['+','.join(cols)+']')
    params['nDetections.lte']=n
    params['nDetections.gte']=1
    params['raMeanErr.lte']=.16
    params['epochMean.gte']=54500
    dest=folder/(hashlib.sha256(str(params).encode()).hexdigest()[:18]+'.csv.gz')
    if not dest.exists():
        start=time.monotonic()
        with requests.get(url+'mean.csv',params=params,stream=True,timeout=(18,160)) as r:
            r.raise_for_status()
            a=bytearray()
            for part in r.iter_content(131072):
                a.extend(part)
                if len(a)>24_000_000:raise ValueError('dense field')
        if not a.lower().startswith(b'objid,') or not a.endswith(b'\n'):raise ValueError(a[:280])
        if a.count(b'\n')>=80002:raise ValueError('page overflow')
        print('retrieved',ra,dec,rad,a.count(b'\n')-1,'seconds',round(time.monotonic()-start,2),flush=True)
        write(dest,a)
    d=pd.read_csv(dest)
    assert d.nDetections.between(1,n).all() and max(d.raMeanErr,default=0)<=.161
    return d


def test(ra,dec,rad,name):
    d=fetch(ra,dec,rad)
    print(d.head(2).to_string(index=False),flush=True)
    print(len(d),d.epochMean.describe(),d.epochMean.nunique(),flush=True)
    d=d[d.epochMean.between(54500,58000)]
    if not len(d):return
    cat=Catalog()
    j=next(k for k,v in enumerate(cat.name) if v.endswith(' '+name))
    t,ix=np.unique(d.epochMean,return_inverse=True)
    a=Fit(t,'F51',t*0,t*0,.17,epoch=cat.t[j])
    u,_,_=a.evaluate(state(cat,j),a.t,a.obs)
    sep=AS*norm(vec(d.raMean,d.decMean)-u[ix])
    print('exposures',len(t),'inside',sum(AS*norm(vec(ra,dec)-u)<3600*rad),'near',sum(sep<1.2),flush=True)
    print(d.assign(sep=sep).nsmallest(4,'sep').round(6).to_string(index=False),flush=True)


if __name__=='__main__':
    test(25.0229348,-4.0673916,.18,'Eris')
