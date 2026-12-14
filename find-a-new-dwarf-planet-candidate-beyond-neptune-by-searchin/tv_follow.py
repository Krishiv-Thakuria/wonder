"""Follow the blind recovery of 2013 TV158 through all field 28 epochs."""
import argparse,gzip
from pathlib import Path
from io import StringIO
import numpy as np,pandas as pd
from crowded_confirmation import store,filters,project
from crowded_known import out,dest,name,sample,Catalog,state,solve,archive,rms,exact
from sky import norm,vec,AS


def recover():
    center=(37.,-4.5)
    src=dest/'0028.csv.gz'
    e,raw=store(src,out/'predictions',center)
    cat=Catalog()
    j=np.flatnonzero(cat.name==name).item()
    rd,_=exact(cat,j,e.mid.values)
    sky=project(rd,center)
    print('exposures',len(e),'catalog rows',len(raw),flush=True)
    hits={}
    for i in range(0,len(raw),200000):
        x=raw[i:i+200000]
        xy=sky[x['exp']]
        keep=np.hypot(xy[:,0]-x['x'],xy[:,1]-x['y'])<1.
        for z in x[keep]:hits[z['id'].decode()]=z['exp']
    with gzip.open(src,'rt') as f:
        header=f.readline()
        a=pd.read_csv(StringIO(header+''.join(line for line in f if line.split(',',1)[0] in hits)))
    assert len(a)==len(hits)
    exp=e.iloc[a.id.map(hits).values].reset_index(drop=True)
    a['start']=a.mjd
    a['mjd']=exp.mid
    a['expnum']=exp.expnum
    a['filter']=exp['filter']
    a['V']=a.mag+a['filter'].map(filters)
    a['blind']=a.id.isin(pd.read_csv(sample).id)
    return a.sort_values('mjd').reset_index(drop=True)


def test(a):
    cat=Catalog()
    j=np.flatnonzero(cat.name==name).item()
    rd,_=exact(cat,j,a.mjd.values)
    a['catalog']=AS*norm(vec(*rd.T)-vec(a.ra,a.dec))
    old=archive(name)
    dt=abs(old['mjd'][:,None]-a.mjd.values)
    a['seconds']=dt.min(axis=0)*86400.
    keep=dt.min(axis=1)>.5
    g=solve(old[keep],state(cat,j),cat.t[j])
    rd,cov,_=g.predict(a.mjd.values,'W84')
    a['independent']=AS*norm(vec(*rd.T)-vec(a.ra,a.dec))
    a['sigma']=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
    print('public',len(old),'after night exclusions',sum(keep),'prior RMS',g.rms)
    print('measurements',len(a),'nights',a.mjd.astype(int).nunique(),'span',np.ptp(a.mjd),
          'initial',sum(a.blind),'within 5s',sum(a.seconds<5))
    print('prediction RMS',rms(a.independent),'max',a.independent.max())
    print(a[['id','expnum','mjd','filter','mag','flags','blind','independent','seconds']].round(4).to_string(index=False))
    new=a[(a.seconds>5)&(a.independent<.5)]
    print('additions',len(new),'nights',new.mjd.astype(int).nunique(),'no flags',sum(new['flags']==0))
    out.mkdir(exist_ok=True,parents=True)
    a.to_csv(out/'tv158-all.csv',index=False)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--frozen',action='store_true')
    test(pd.read_csv('measurements/tv158-all.csv') if p.parse_args().frozen else recover())
