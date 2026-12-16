"""Replay the 2019 W84 link to the 86-day discovery arc of 2026 BP17."""
from sky import vec,norm,AS,elements
from orbit import Fit
from decam_colortest import timed,all_visits
from decam_transfer import out
from canfind_profile import statecols
from known import Catalog
from proximity import state
from pathlib import Path
import numpy as np,pandas as pd,sys

archive=Path('measurements/bp17')
name='2026 BP17'
def freeze():
    p=out/'late'/'trial52'
    archive.mkdir(exist_ok=True)
    x=pd.read_csv(p/'motion.csv')
    e=all_visits()
    u=e[e.exposure.isin(x.exposure)].copy()
    u.to_csv(archive/'visits.csv',index=False)
    z=x.drop(columns=['expnum','start','exptime','V','sig','code','id','sigma'])
    z['mjd']=x.start
    z.to_csv(archive/'positions.csv',index=False)
    a=pd.read_csv(p/'published.csv')
    a.to_csv(archive/'discovery.csv',index=False)
    t=pd.read_csv(p.parent/'selection.csv')
    seed=t[t.trial==52][['epoch','ids']+statecols]
    seed.to_csv(archive/'candidate.csv',index=False)
    c=Catalog()
    j=np.flatnonzero(c.name==name).item()
    pd.DataFrame([dict(epoch=c.t[j],**dict(zip(statecols,state(c,j))))]).to_csv(archive/'nominal.csv',index=False)
def fit(y,r):
    return Fit(y.mjd,y.code.to_numpy(),y.ra,y.dec,y.sig,epoch=r.epoch,limits=(55000.,62000.)).solve(r[statecols].to_numpy(float))
def errors(f,y):
    u,c,_=f.predict(y.mjd.to_numpy(),y.code.to_numpy())
    return AS*norm(vec(*u.T)-vec(y.ra,y.dec)),np.sqrt(np.linalg.eigvalsh(c)[:,1])
def verify(path=archive):
    x=timed(pd.read_csv(path/'positions.csv'),pd.read_csv(path/'visits.csv')).assign(code='W84')
    u=pd.read_csv(path/'discovery.csv')
    r=pd.read_csv(path/'candidate.csv').iloc[0]
    s=pd.read_csv(path/'nominal.csv').iloc[0]
    assert len(x)==20 and x.measid.is_unique and x.expnum.is_unique and len(u)==10 and (u.code=='X05').all()
    x['night']=(x.mjd-.6).astype(int)
    a=x[x.objectid.isin(r.ids.split())]
    b=x[~x.objectid.isin(r.ids.split())]
    assert len(a)==16 and len(b)==4 and b.night.nunique()==1
    f=fit(a,r)
    gap,unc=errors(f,b)
    print('fourth night',gap,unc)
    assert max(gap)<.31
    first=fit(x,r)
    m,e=errors(first,u)
    print('2019 to 2026',min(m),max(m),min(e),max(e))
    later=fit(pd.concat([x,u.iloc[:6]],ignore_index=True),r)
    y,v=errors(later,u.iloc[6:])
    print('remaining 2026',y,v)
    assert max(y)<.46
    b=pd.concat([x,u],ignore_index=True)
    f=fit(b,r)
    print('total',len(b),'rms',f.rms,'worst',max(norm(f.res)),elements(f.state))
    assert f.rms<.14 and max(norm(f.res))<.45
    results=[]
    for n,w in x.groupby('night'):
        g=fit(pd.concat([x[x.night!=n],u],ignore_index=True),s)
        q,t=errors(g,w)
        print('night',n,len(w),max(q),max(t))
        assert max(q)<.43
        results.extend(dict(measid=i,night=n,gap=j,major=k) for i,j,k in zip(w.measid,q,t))
    if '--freeze' in sys.argv:
        pd.DataFrame(results).to_csv(path/'tests.csv',index=False)
        pd.DataFrame([dict(epoch=f.epoch,**dict(zip(statecols,f.state)),**elements(f.state))]).to_csv(path/'fit.csv',index=False)
    return f
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    verify()
