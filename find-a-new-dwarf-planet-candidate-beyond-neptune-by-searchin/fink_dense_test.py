"""Inspect each apparent four-night track in the densely sampled field."""
import numpy as np,pandas as pd
from fink_search import output
from fink_orbits import obs,Arc
from fink_known import solve,archive
from known import Catalog
from proximity import state
from sky import norm,vec,AS,elements
from verify_visits import residual

def run():
    p=output(1,1800)
    a=pd.read_csv(p/'alerts.csv')
    cat=Catalog()
    for r in pd.read_csv(p/'quads.csv').itertuples():
        ids=list(map(int,r.ids.split(',')))
        b=a.iloc[ids]
        x=obs(b)
        j=np.flatnonzero(cat.name==r.near)[0]
        print(r.near,b.diaSourceId.tolist(),flush=True)
        ar=Arc(x)
        sol=ar.grid(nr=1200,nv=35)
        if sol is None:
            print('no bound initial arc')
            continue
        st,c,rms,lo,hi=sol
        print('bound grid rms',rms,'range',lo,hi,flush=True)
        try:
            f=solve(x,st,ar.epoch)
            print('free fit rms',f.rms,{k:round(float(v),4) for k,v in elements(f.state).items()},flush=True)
        except Exception as e:print('free fit failed',type(e).__name__)
        try:
            old=archive(r.near)
            dif=np.abs(x['mjd'][:,None]-old['mjd'])
            sep=norm(vec(x['ra'],x['dec'])[:,None]-vec(old['ra'],old['dec']))*AS
            print('same epoch matches',((dif<.0001)&(sep<1.)).any(axis=1).sum(),flush=True)
            g=solve(old,state(cat,j),cat.t[j])
            err=residual(g,x)
            sig=np.sqrt(np.linalg.eigvalsh(g.predict(x['mjd'],x['code'])[1])[:,1])
            print('catalog prediction',err.round(3),'major sigma',sig.round(3),flush=True)
            if err.max()>1:
                h=solve(np.r_[old,x],g.state,cat.t[j])
                print('forced joint rms',h.rms,'new max',norm(h.res[-len(x):]).max(),flush=True)
        except Exception as e:print('no comparison',type(e).__name__,flush=True)

if __name__=='__main__':run()
