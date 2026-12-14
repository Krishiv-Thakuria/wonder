"""Measure sensitivity to six known TNOs and reject accidental group members."""
import argparse,time
from pathlib import Path
import numpy as np,pandas as pd
from ztf_tracks import root,site
from ztf_review import folder
from ztf_fit import data,fit,predict,join,rms
from ztf_sweep import controls,get,objects,dest
from sky import norm,vec,AS,basis,unit,elements
from known import Catalog
from proximity import state
from orbit import Fit

names=['Eris','Sedna','Gonggong','Makemake','Orcus','Varuna']
saved=Path('measurements')
shifts=np.array([[x,y] for x in [-12.,0.,12.] for y in [-12.,0.,12.] if x or y])


def core(g):
    """Fit the strongest half of the support ranking and re-admit all inliers."""
    lo,hi=g.mjd.min()-1,g.mjd.max()+1
    ranks=g.sort_values(['support','mjd'],ascending=[False,True])
    trial=ranks.head(max(6,(len(g)+1)//2)).sort_values('mjd')
    if trial.mjd.astype(int).nunique()<4:return g.iloc[:0]
    f=fit(trial,limits=(lo,hi))
    last=set()
    for step in range(6):
        err,s=predict(f,g)
        use=g[err<np.clip(4*s+.45,1.,5. if step==0 else 1.5)]
        if use.mjd.astype(int).nunique()<4:return g.iloc[:0]
        if set(use.id)==last:break
        last=set(use.id)
        f=fit(use,f,(lo,hi))
    e=elements(f.state)
    if f.rms>.32 or e['q']<8 or e['a']<0:return g.iloc[:0]
    return use


def recover(a):
    rows=[]
    for k,g in a.groupby('group'):
        if g.mjd.astype(int).nunique()<5:continue
        try:
            c=core(g)
        except (ValueError,np.linalg.LinAlgError):continue
        if len(c):rows.append(c)
    return pd.concat(rows).sort_values('mjd') if rows else a.iloc[:0]


def truth(cat,i,d):
    j=next(j for j,n in enumerate(cat.name) if n.endswith(' '+names[i]))
    t,ix=np.unique(d.mjd.values,return_inverse=True)
    f=Fit(t,site,np.zeros(len(t)),np.zeros(len(t)),.20,epoch=cat.t[j])
    p=f.evaluate(state(cat,j),f.t,f.obs)[0]
    xyz=vec(d.ra,d.dec)
    delta=norm(xyz-p[ix])*AS
    frame=basis(p)[:,:2,:]
    offsets=[]
    for xy in shifts:
        v=unit(p+np.einsum('i,nij->nj',xy,frame)/AS)
        offsets.append(int(sum(norm(xyz-v[ix])*AS<1.25)))
    return delta,offsets


def infer(i,g):
    selected=recover(g)
    if len(selected)==0:return selected,None
    d,f=join(selected.sort_values('mjd'))
    e=elements(f.state)
    return d,dict(r=e['r'],rms=f.rms,worst=max(d.sep),seasons=d.group.nunique(),nights=d.mjd.astype(int).nunique())


def live(n):
    cat=Catalog()
    stats=[]
    members=[]
    for i in range(n):
        w=folder(i)
        if not (w/'run.json').exists():raise FileNotFoundError(w)
        d=get(objects(*controls[i])).rename(columns={'oid':'id','firstmjd':'mjd','meanra':'ra','meandec':'dec'})
        q=pd.read_csv(w/'sources.csv.gz',dtype={'id':str})
        z=data(w)
        found,info=infer(i,z)
        sep,offsets=truth(cat,i,d)
        d['sep']=sep
        d['match']=sep<1.25
        d['kept']=d.id.isin(q.id)
        d['grouped']=d.id.isin(z.id)
        d['recovered']=d.id.isin(found.id)
        d['tile']=i
        m=d[d.match]
        stat=dict(tile=i,name=names[i],raw=len(d),kept=len(q),linked=len(z),target=len(m),
                  kept_target=int(m.kept.sum()),grouped_target=int(m.grouped.sum()),
                  recovered=int(m.recovered.sum()),extra=int((~d.match&d.recovered).sum()),
                  ctrl=sum(offsets),**(info or {}))
        print('result',stat,flush=True)
        stats.append(stat)
        g=d[d.match|d.grouped].merge(z[['id','support','group','r0']],on='id',how='left')
        members.append(g)
    a=pd.concat(members,ignore_index=True)
    b=pd.DataFrame(stats)
    a.to_csv(dest/'ztf-members.csv',index=False)
    b.to_csv(dest/'ztf-stages.csv',index=False)
    return a,b


def check():
    a=pd.read_csv(saved/'ztf-members.csv')
    b=pd.read_csv(saved/'ztf-stages.csv')
    cat=Catalog()
    for r in b.itertuples():
        x=a[a.tile==r.tile].sort_values(['mjd','ra']).reset_index(drop=True)
        g=x[x.grouped].copy()
        d,info=infer(r.tile,g)
        assert set(d.id)==set(x[x.recovered].id)
        assert int((x.match&x.recovered).sum())==r.recovered
        assert sum(x.grouped)==r.linked
        if len(x):
            sep,_=truth(cat,r.tile,x)
            print(names[r.tile],'saved matches',r.target,'current catalog matches',sum(sep<1.25))
        if info:assert abs(info['rms']-r.rms)<.0001
    print(b.round(4).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--live',action='store_true')
    p.add_argument('--count',type=int,default=6)
    a=p.parse_args()
    if a.live:live(a.count)
    else:check()
