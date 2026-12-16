"""Test whether the public 2026 DO69 astrometry can explain the four archival nights."""
from decam_march import w,statecols,timed,profile
from known import Catalog
from proximity import state
from duplicate import archive
from sky import vec,AS,norm,elements
from orbit import Fit
from scipy.stats import chi2
import numpy as np,pandas as pd
def records(w):
    data=archive('2026 DO69')
    y=pd.DataFrame({k:data[k] for k in ('ra','dec','mjd','mag')})
    y['code']=np.char.decode(data['code'])
    y.to_csv(w/'DO69.csv',index=False)
    print('observations',len(y),y.groupby('code').mjd.agg(['size','min','max']),flush=True)
def fit(w):
    y=pd.read_csv(w/'DO69.csv',dtype={'code':str}).assign(sig=.16)
    x=pd.read_csv(w/'updated.csv').assign(code='W84')
    c=Catalog(w) if (w/'Distant.txt').exists() else Catalog()
    j=np.flatnonzero(c.name=='2026 DO69').item()
    s=state(c,j)
    epoch=c.t[j]
    z=pd.concat([x,y],ignore_index=True)
    path=[]
    for name,b in [('current',y),('combined',z)]:
        f=Fit(b.mjd,b.code.to_numpy(),b.ra,b.dec,b.sig,epoch=epoch,limits=(55000,62000)).solve(s)
        u,cov,_=f.predict(z.mjd,z.code.to_numpy())
        gap=AS*norm(vec(*u.T)-vec(z.ra,z.dec))
        sig=np.sqrt(np.linalg.eigvalsh(cov)[:,1])
        el=elements(f.state)
        print(name,'rms',f.rms,'p',chi2.sf(f.chi2,2*len(b)-6),'max',max(norm(f.res)),'archive',np.round([min(gap[:len(x)]),max(gap[:len(x)]),np.median(sig[:len(x)])],4),flush=True)
        print({k:round(v,5) for k,v in el.items()})
        if name=='current':s=f.state
        path.append(dict(name=name,epoch=f.epoch,rms=f.rms,chi=f.chi2,**el,**dict(zip(statecols,f.state))))
        z[name]=gap
        z[name+'_sigma']=sig
    z.to_csv(w/'residuals.csv',index=False)
    pd.DataFrame(path).to_csv(w/'solutions.csv',index=False)
    return f
if __name__=='__main__':
    if not (w/'DO69.csv').exists():records(w)
    fit(w)
