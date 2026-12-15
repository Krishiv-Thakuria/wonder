"""Audit short-window fits against published alert IDs and MPC discovery arcs."""
from rubin_within import out,ROOT,json,time,argparse
from xmm_candidates import unpack,tag,cols,force
from known import Catalog
from proximity import state
from rubin_prior import sources
from duplicate import archive
from orbit import Fit
from sky import AS,norm,vec,elements
import numpy as np,pandas as pd
from pathlib import Path
here=Path('measurements')
def screen():
    w,a=sources()
    # Cerati 2026 section 4.5 identifies these as the same body.
    a['designation']=a.designation.replace({'2000 QK252':'2025 NJ194'})
    for name,r,d in unpack(out,146):
        x=a[a.diaSourceId.isin(d.measurement_id)]
        names=x.designation.unique().tolist()
        if len(names)>1:
            print('mixed references',name,r.case,names,flush=True)
            continue
        key=tag(name,r)
        yield key,r,d.assign(key=key,prior=d.measurement_id.isin(x.diaSourceId)),names[0] if names else r.near
def original(label):
    a=archive(label)
    d=pd.DataFrame({k:a[k] for k in ('mjd','ra','dec','mag')})
    d['code']=np.char.strip(np.char.decode(a['code']))
    return d
def fit(b,d,z,log=True):
    u=d.sort_values('utc').copy()
    same=b[b.code=='X05']
    if len(same):
        dt=abs(u.utc.to_numpy()[:,None]-same.mjd.to_numpy())*86400
        u['mpc']=dt.min(axis=1)<3.
    else:u['mpc']=False
    u['extra']=~u.mpc&~u.prior
    def extend(start,w):
        t=pd.concat([b,w.assign(code='X05',mjd=w.utc)],ignore_index=True)
        f=Fit(t.mjd,t.code,t.ra,t.dec,.16,epoch=z.epoch,limits=(min(t.mjd.min(),u.utc.min()),max(t.mjd.max(),u.utc.max())))
        return f.solve(start)
    a=extend(z[cols].to_numpy(float),u[:0])
    prior=extend(a.state,u[u.prior&~u.mpc])
    f=extend(prior.state,u[~u.mpc])
    for h,key in [(a,'discovery'),(prior,'priorFit'),(f,'joint')]:
        pred,c,_=h.predict(u.utc.to_numpy(),'X05')
        u[key]=AS*norm(vec(*pred.T)-vec(u.ra,u.dec))
        u[key+'sigma']=np.sqrt(np.linalg.eigvalsh(c)[:,1])
    result=dict(key=u.key.iloc[0],name=z['name'],n=len(u),days=u.utc.astype(int).nunique(),old=len(b),prior=int(u.prior.sum()),
            mpc=int(u.mpc.sum()),extra=int(u.extra.sum()),newnight=len(set(u[u.extra].utc.astype(int))-set(pd.concat([b.mjd,u[~u.extra].utc]).astype(int))),
            rms=f.rms,worst=norm(f.res).max(),oldmax=u.discovery.max(),hold=u[u.extra].priorFit.max(),
            jointmax=u.joint.max(),span=np.ptp(np.r_[b.mjd,u.utc]),initial=np.ptp(b.mjd),**elements(f.state))
    if log:print('test',result['key'],result['name'],len(b),len(d),result['extra'],round(f.rms,3),round(result['worst'],3),
            round(result['oldmax'],3),round(result['hold'],3),round(result['span'],1),flush=True)
    return result,u
def prepare(prefix='2025 '):
    cat=Catalog()
    w=out/'prior'
    w.mkdir(exist_ok=True)
    fail=0
    for key,r,d,label in screen():
        if d.prior.all() or not label.startswith(prefix):continue
        if (ROOT/'halt').exists() or (out/'stop').exists():return
        if (w/f'{key}-summary.csv').exists():continue
        j=np.flatnonzero(cat.name==label).item()
        z=pd.Series(dict(name=label,epoch=cat.t[j],**dict(zip(cols,state(cat,j)))))
        try:
            b=original(label)
            q,u=fit(b,d,z)
            b.assign(key=key).to_csv(w/f'{key}-old.csv',index=False)
            pd.DataFrame([z]).assign(key=key).to_csv(w/f'{key}-initial.csv',index=False)
            u.to_csv(w/f'{key}-detections.csv',index=False)
            pd.DataFrame([q]).to_csv(w/f'{key}-summary.csv',index=False)
            fail=0
        except Exception as e:
            print('problem',key,label,type(e).__name__,str(e)[:100],flush=True)
            fail+=1
            if fail>=3 or getattr(getattr(e,'response',None),'status_code',0) in [401,403,429]:return
            time.sleep(52)
if __name__=='__main__':prepare()
