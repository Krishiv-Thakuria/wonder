"""Fit the largest blind association first. Test other groups before identification."""
import argparse,json
from pathlib import Path
import pandas as pd,numpy as np
from orbit import Fit
from sky import vec,AS,norm,tdb,elements
from ztf_tracks import root,site
from ztf_catalog import cone,path
from known import Catalog
from proximity import state

demo=root/(path(cone(26.4,-1.25,1.5)).name[:16]+'-55')
sample=Path('measurements/ztf-control.csv')
sigma=.20


def data(where):
    q=pd.read_csv(where/'quad.csv.gz')
    d=pd.read_csv(where/'sources.csv.gz',dtype={'id':str})
    assert q.member.is_unique
    a=d.iloc[q.member].reset_index(drop=True)
    a['group']=q.group
    a['support']=q.support
    a['r0']=1./q.g
    return a


def fit(d,guess=None,limits=None):
    f=Fit(d.mjd.values,site,d.ra.values,d.dec.values,sigma,limits=limits,
          epoch=None if guess is None else guess.epoch)
    return f.solve(f.initial(d.r0.median()) if guess is None else guess.state)


def rms(v):return np.sqrt(np.mean(np.square(v)))


def predict(f,d):
    rd,c,_=f.predict(d.mjd.values,site)
    return AS*norm(vec(*rd.T)-vec(d.ra,d.dec)),np.sqrt(np.linalg.eigvalsh(c)[:,1])


def join(a):
    """Pick the component with the most nights. Add only other agreeing groups."""
    limits=(a.mjd.min()-3,a.mjd.max()+3)
    counts=a.groupby('group').mjd.agg(lambda t:t.astype(int).nunique())
    seed=counts.idxmax()
    sel={seed}
    f=fit(a[a.group==seed],limits=limits)
    print('seed',seed,'RMS',round(f.rms,4),'distance',round(elements(f.state)['r'],3),flush=True)
    audit=[]
    while True:
        other=a[~a.group.isin(sel)]
        if not len(other):break
        d,s=predict(f,other)
        q=other.assign(sep=d,unc=s)
        g=q.groupby('group').agg(err=('sep','median'),unc=('unc','median'),n=('sep','size'))
        # Limit extrapolations, then update the fit after the best predicted component.
        g=g[(g.err<np.minimum(90.,1.2+4*g.unc))&(g.n>=4)].sort_values('err')
        if not len(g):break
        updated=False
        for k,r in g.iterrows():
            z=a[a.group.isin(sel|{k})]
            trial=fit(z,f,limits)
            st=elements(trial.state)
            if not (trial.rms<.35 and st['q']>8 and st['a']>0):continue
            audit.append(dict(group=k,n=int(r.n),median=r.err,sigma=r.unc,joint=trial.rms))
            sel.add(k)
            updated=True
            f=trial
            break
        if not updated:break
    if audit:print(pd.DataFrame(audit).round(4).to_string(index=False))
    d=a[a.group.isin(sel)].copy()
    d['sep']=norm(f.res)
    return d,f


def catalog(d):
    c=Catalog()
    m=d.iloc[len(d)//2]
    near=c.near(m.mjd,site,m.ra,m.dec)
    j=np.flatnonzero(c.name==near[0][0]).item()
    t=d.mjd.values
    model=Fit(t,site,d.ra.values,d.dec.values,sigma,epoch=c.t[j])
    u,_,_=model.evaluate(state(c,j),model.t,model.obs)
    delta=norm(vec(d.ra,d.dec)-u)*AS
    print('closest',near[0][0],'RMS',round(rms(delta),4),'within 1',sum(delta<1.),'worst',round(delta.max(),4))
    return delta


def audit(a,known=True):
    print('components',a.group.nunique(),'positions',len(a),'nights',a.mjd.astype(int).nunique())
    d,f=join(a)
    print('linked',d.group.nunique(),'positions',len(d),'nights',d.mjd.astype(int).nunique(),
          'span',round(np.ptp(d.mjd),3),'RMS',round(f.rms,4),'maximum',round(d.sep.max(),4))
    print('epoch',round(f.epoch,4),'orbit',{k:round(float(v),5) for k,v in elements(f.state).items()})
    print('formal standard deviations',np.sqrt(np.diag(f.cov)))
    # Refit from the remaining measurements alone for each omission.
    # Use the original groups for membership, never the omitted coordinates
    # to initialize a refit. All dates use UTC MJD at Palomar.
    t=(d.mjd.min()-3,d.mjd.max()+3)
    rows=[]
    for k,g in d.groupby('group'):
        keep=d[d.group!=k]
        first=keep.groupby('group').size().idxmax()
        s=fit(keep[keep.group==first],limits=t)
        h=fit(keep,s,t)
        e,u=predict(h,g)
        rows.append(dict(group=k,first=g.mjd.min(),n=len(g),rms=rms(e),worst=e.max(),median_sigma=np.median(u)))
    table=pd.DataFrame(rows).sort_values('first')
    print(table.round(4).to_string(index=False))
    print('withheld RMS',round(np.sqrt(np.average(table.rms**2,weights=table.n)),4))
    if known:d['catalog']=catalog(d)
    return d,table


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--no-catalog',action='store_true')
    args=p.parse_args()
    a=data(demo) if args.live else pd.read_csv(sample,dtype={'id':str})
    d,report=audit(a,not args.no_catalog)
    if args.live:
        a[['id','oid','mjd','ra','dec','fid','magpsf','sigmapsf','group','support','r0']].to_csv(demo/'control.csv',index=False)
        report.to_csv(demo/'omissions.csv',index=False)
